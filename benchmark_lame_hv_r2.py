"""Time HV and integral R2 on three reproducible 100-point Lame fronts.

Both indicators use integral_r2_tree_free.emit_boxes_3d. HV integrates ordinary
box volume after reflection about (1.1, 1.1, 1.1). R2 uses the existing weighted
reciprocal-box evaluator with ideal point (0, 0, 0). All reported timings are
process CPU times of complete calls, including coordinate conversion and sorting.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import platform
import statistics
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from benchmark_integral_r2_dtlz2 import sample_dtlz2_front
from benchmark_lame_3d import FRONTS, hash_file, front_from_sphere, write_csv
from integral_r2_perspective import benchmark_process_cpu
from integral_r2_tree_free import emit_boxes_3d, integral_r2_3d

ROOT = Path(__file__).resolve().parent
N = 100
SEED = 20260720
HV_REFERENCE = (1.1, 1.1, 1.1)
R2_IDEAL = (0.0, 0.0, 0.0)
REPEATS = 7
MIN_BATCH_SECONDS = 0.25


def hypervolume_3d(points, reference=HV_REFERENCE) -> float:
    """Return minimization HV for finite triples weakly below the reference."""
    ref = tuple(map(float, reference))
    if len(ref) != 3 or not all(math.isfinite(x) for x in ref):
        raise ValueError("expected a finite three-dimensional reference point")
    p = [tuple(map(float, point)) for point in points]
    if any(len(point) != 3 or any(not math.isfinite(x) for x in point) for point in p):
        raise ValueError("expected finite three-dimensional points")
    if any(any(point[j] > ref[j] for j in range(3)) for point in p):
        raise ValueError("the reference point must be weakly worse than every point")
    if not p:
        return 0.0
    corners = [tuple(ref[j] - point[j] for j in range(3)) for point in p]
    return math.fsum(math.prod(hi[j] - lo[j] for j in range(3))
                     for lo, hi in emit_boxes_3d(corners))


def hypervolume_3d_slicing(points, reference=HV_REFERENCE) -> float:
    """Independent, untimed HV check using x slabs and a direct yz sweep."""
    p = [tuple(map(float, point)) for point in points]
    rx, ry, rz = reference
    levels = sorted({point[0] for point in p} | {rx})
    volumes = []
    for left, right in zip(levels, levels[1:]):
        active = sorted((y, z) for x, y, z in p if x <= left)
        if not active:
            continue
        previous_y = active[0][0]
        lowest_z = rz
        areas = []
        for y, z in active:
            areas.append((y - previous_y) * (rz - lowest_z))
            lowest_z = min(lowest_z, z)
            previous_y = y
        areas.append((ry - previous_y) * (rz - lowest_z))
        volumes.append((right - left) * math.fsum(areas))
    return math.fsum(volumes)


def cpu_model() -> str:
    if os.name == "nt":
        import winreg
        with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE,
                            r"HARDWARE\DESCRIPTION\System\CentralProcessor\0") as key:
            return winreg.QueryValueEx(key, "ProcessorNameString")[0].strip()
    return platform.processor() or platform.machine()


def read_csv(path):
    with Path(path).open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def timing_stats(measurement):
    ms = np.array(measurement.seconds_per_call) * 1000.0
    return {
        "median_cpu_ms": float(np.median(ms)),
        "q25_cpu_ms": float(np.quantile(ms, 0.25)),
        "q75_cpu_ms": float(np.quantile(ms, 0.75)),
        "minimum_cpu_ms": float(ms.min()),
        "maximum_cpu_ms": float(ms.max()),
    }


def run(output_dir: Path):
    output_dir.mkdir(parents=True, exist_ok=True)
    sphere = sample_dtlz2_front(N, 3, SEED)
    previous = read_csv(ROOT / "reproducibility/lame-3d-20261205/lame_3d_trials.csv")
    expected_r2 = {r["front"]: float(r["r2"]) for r in previous
                   if int(r["seed"]) == SEED and int(r["n"]) == N}
    summaries, batches, samples, input_hashes = [], [], [], []
    max_hv_difference = 0.0
    order = []
    for index, (gamma, shape) in enumerate(FRONTS):
        points = front_from_sphere(sphere, gamma)
        assert points.shape == (N, 3)
        assert np.all(points >= R2_IDEAL) and np.all(points < HV_REFERENCE)
        assert np.max(np.abs(np.sum(points**gamma, axis=1)-1)) < 3e-14
        input_hashes.append({"front": shape, "float64_le_sha256":
                             hashlib.sha256(np.asarray(points, dtype="<f8").tobytes()).hexdigest()})
        for i, point in enumerate(points):
            samples.append({"front": shape, "gamma": gamma, "seed": SEED, "point": i,
                            "p1": point[0], "p2": point[1], "p3": point[2]})

        hv = hypervolume_3d(points)
        independent_hv = hypervolume_3d_slicing(points)
        r2 = integral_r2_3d(points)
        assert math.isclose(hv, independent_hv, rel_tol=1e-12, abs_tol=1e-14)
        assert math.isclose(r2, expected_r2[shape], rel_tol=1e-12, abs_tol=1e-14)
        max_hv_difference = max(max_hv_difference, abs(hv-independent_hv))
        functions = {"hv": lambda: hypervolume_3d(points),
                     "r2": lambda: integral_r2_3d(points)}
        indicators = ("hv", "r2") if index % 2 == 0 else ("r2", "hv")
        order.append({"front": shape, "indicators": indicators})
        measurements = {}
        for indicator in indicators:
            measurement = benchmark_process_cpu(functions[indicator], repeats=REPEATS,
                                                min_batch_seconds=MIN_BATCH_SECONDS)
            measurements[indicator] = measurement
            for batch, duration in enumerate(measurement.batch_cpu_nanoseconds, 1):
                batches.append({"front": shape, "gamma": gamma, "seed": SEED, "n": N,
                                "indicator": indicator, "batch": batch,
                                "calls_per_batch": measurement.calls_per_batch,
                                "batch_cpu_ns": duration,
                                "cpu_ms_per_call": duration/(1e6*measurement.calls_per_batch)})
            print(f"{shape} {indicator}: {1000*measurement.median_seconds_per_call:.6f} ms per call", flush=True)
        hv_stats, r2_stats = (timing_stats(measurements[k]) for k in ("hv", "r2"))
        summaries.append({"front": shape, "gamma": gamma, "seed": SEED, "n": N,
                          "hv_reference_x": HV_REFERENCE[0], "hv_reference_y": HV_REFERENCE[1],
                          "hv_reference_z": HV_REFERENCE[2], "r2_ideal_x": 0, "r2_ideal_y": 0,
                          "r2_ideal_z": 0, "hv": hv, "independent_hv": independent_hv,
                          "r2": r2, "timing_batches": REPEATS,
                          **{"hv_"+k: v for k, v in hv_stats.items()},
                          **{"r2_"+k: v for k, v in r2_stats.items()},
                          "r2_to_hv_cpu_ratio": r2_stats["median_cpu_ms"]/hv_stats["median_cpu_ms"]})

    for filename, rows in [("hv_r2_100_summary.csv", summaries),
                           ("hv_r2_100_cpu_batches.csv", batches),
                           ("hv_r2_100_points.csv", samples)]:
        write_csv(output_dir/filename, rows)
    clock = time.get_clock_info("process_time")
    source_files = ["benchmark_lame_hv_r2.py", "test_lame_hv_r2.py", "benchmark_lame_3d.py",
                    "benchmark_integral_r2_dtlz2.py", "integral_r2_tree_free.py",
                    "integral_r2_perspective.py", "requirements-lame.txt", "requirements-verification.txt"]
    metadata = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "python": platform.python_version(), "platform": platform.platform(),
        "cpu_model": cpu_model(), "logical_cpu_count": os.cpu_count(), "numpy": np.__version__,
        "n_per_front": N, "seed": SEED, "front_exponents": [g for g, _ in FRONTS],
        "hv_reference": HV_REFERENCE, "r2_ideal_point": R2_IDEAL,
        "reference_choice": "All fronts have unit axis intercepts. The common HV reference adds a 0.1 margin to every coordinate of the true nadir (1,1,1).",
        "sampling": "The first 100 sphere points from seed 20260720, with the same Lame power map as benchmark_lame_3d.py. One point set per shape, with no added axis endpoints.",
        "r2_measure": "Unnormalised coordinate simplex integral. The simplex mass is 1/2.",
        "hv_algorithm": "emit_boxes_3d on corners r-p, followed by ordinary box volumes",
        "r2_algorithm": "Unchanged integral_r2_tree_free.integral_r2_3d, using emit_boxes_3d on reciprocal corners and weighted box integrals",
        "timing_scope": "Complete Python indicator calls include input conversion, reference checks, coordinate transformation, sorting, box emission, and summation. Sampling, independent verification, warm-up, calibration, and file writes are excluded.",
        "timing_statistic": "Median per-call process CPU time across seven equal-size batches for one fixed point set per front. Every retained batch takes at least 0.25 CPU seconds. Function-call and Python loop overhead are included.",
        "clock": {"function": "time.process_time_ns", "implementation": clock.implementation,
                  "reported_resolution_seconds": clock.resolution, "monotonic": clock.monotonic},
        "repeats": REPEATS, "minimum_batch_seconds": MIN_BATCH_SECONDS,
        "measurement_order": order, "single_threaded_indicator_code": True,
        "scope_limit": "These timings compare these Python implementations on the recorded machine. They are not a benchmark of optimized compiled HV libraries.",
        "input_hashes": input_hashes,
        "checks": {"maximum_independent_hv_difference": max_hv_difference,
                   "r2_matches_published_seed_20260720_n100": True},
        "text_hash_format": "SHA-256 of UTF-8 text with LF line endings. Binary input hashes use little-endian float64 bytes.",
        "source_sha256": {name: hash_file(ROOT/name) for name in source_files},
        "output_sha256": {p.name: hash_file(p) for p in sorted(output_dir.glob("*.csv"))},
    }
    (output_dir/"hv_r2_100_metadata.json").write_text(json.dumps(metadata, indent=2)+"\n", encoding="utf-8", newline="\n")
    print(f"Stored {len(samples)} points, {len(summaries)} result rows, and {len(batches)} CPU batches.", flush=True)


def validate_run(directory: Path):
    metadata = json.loads((directory/"hv_r2_100_metadata.json").read_text(encoding="utf-8"))
    for name, digest in metadata["source_sha256"].items():
        assert hash_file(ROOT/name) == digest, ("source hash", name)
    for name, digest in metadata["output_sha256"].items():
        assert hash_file(directory/name) == digest, ("output hash", name)
    summaries = read_csv(directory/"hv_r2_100_summary.csv")
    batches = read_csv(directory/"hv_r2_100_cpu_batches.csv")
    samples = read_csv(directory/"hv_r2_100_points.csv")
    assert len(summaries) == 3 and len(batches) == 42 and len(samples) == 300
    for row in summaries:
        for indicator in ("hv", "r2"):
            group = [b for b in batches if b["front"] == row["front"] and b["indicator"] == indicator]
            assert len(group) == REPEATS
            calls = {int(b["calls_per_batch"]) for b in group}
            assert len(calls) == 1 and min(calls) > 0
            per_call = []
            for batch in group:
                assert int(batch["batch_cpu_ns"]) >= math.ceil(MIN_BATCH_SECONDS*1e9)
                ms = int(batch["batch_cpu_ns"])/(1e6*int(batch["calls_per_batch"]))
                assert math.isclose(ms, float(batch["cpu_ms_per_call"]), rel_tol=1e-14)
                per_call.append(ms)
            assert math.isclose(statistics.median(per_call), float(row[indicator+"_median_cpu_ms"]), rel_tol=1e-14)
    return summaries, samples


def check_results(actual_dir: Path, expected_dir: Path):
    actual, actual_samples = validate_run(actual_dir)
    expected, expected_samples = validate_run(expected_dir)
    assert actual_samples == expected_samples, "sampled points differ"
    for a, b in zip(actual, expected):
        for key in a:
            if "cpu" in key:
                continue  # Timings depend on the machine and current conditions.
            try:
                av, bv = float(a[key]), float(b[key])
            except ValueError:
                assert a[key] == b[key], key
            else:
                assert math.isclose(av, bv, rel_tol=1e-10, abs_tol=1e-12), key
    print("Verified all 300 points and three HV/R2 result rows. Both runs have 42 valid positive CPU batches and consistent hashes.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=Path("reproduced/lame-hv-r2-100"))
    parser.add_argument("--check-against", type=Path)
    args = parser.parse_args()
    run(args.output_dir)
    validate_run(args.output_dir)
    if args.check_against:
        check_results(args.output_dir, args.check_against)


if __name__ == "__main__":
    main()
