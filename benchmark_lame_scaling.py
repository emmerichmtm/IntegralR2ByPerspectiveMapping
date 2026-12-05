"""Measure HV and integral R2 scaling on nested 3-D Lame front samples.

The original 100-point experiment is retained unchanged. This extension reruns
all four sizes in one experiment, using the same evaluator implementations.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
import math
import os
import platform
import random
import subprocess
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from benchmark_integral_r2_dtlz2 import sample_dtlz2_front
from benchmark_lame_3d import FRONTS, front_from_sphere, hash_file, write_csv
from benchmark_lame_hv_r2 import (
    HV_REFERENCE, R2_IDEAL, MIN_BATCH_SECONDS, REPEATS, SEED,
    cpu_model, hypervolume_3d, hypervolume_3d_slicing, read_csv, timing_stats,
)
from integral_r2_perspective import benchmark_process_cpu
from integral_r2_tree_free import integral_r2_3d

ROOT = Path(__file__).resolve().parent
SIZES = (100, 200, 400, 800)
ORDER_SEED = 20261205
PREFIX = "lame_scaling_"
SOURCE_FILES = (
    "benchmark_lame_scaling.py", "plot_lame_scaling.py",
    "benchmark_lame_hv_r2.py", "benchmark_lame_3d.py",
    "benchmark_integral_r2_dtlz2.py", "integral_r2_tree_free.py",
    "integral_r2_perspective.py", "requirements-lame-scaling.txt",
    "requirements-lame.txt", "requirements-verification.txt",
)


def hardware_details():
    if os.name != "nt":
        return {"logical_cpu_count": os.cpu_count()}
    command = (
        "$c = Get-CimInstance Win32_Processor; "
        "$s = Get-CimInstance Win32_ComputerSystem; "
        "@{physical_cpu_cores=($c.NumberOfCores | Measure-Object -Sum).Sum; "
        "logical_cpu_count=($c.NumberOfLogicalProcessors | Measure-Object -Sum).Sum; "
        "physical_memory_bytes=$s.TotalPhysicalMemory} | ConvertTo-Json -Compress"
    )
    result = subprocess.run(["powershell.exe", "-NoProfile", "-Command", command],
                            capture_output=True, text=True, check=True,
                            creationflags=subprocess.CREATE_NO_WINDOW)
    return json.loads(result.stdout)


def scaling_statistics(rows):
    """Fit log(time) = intercept + beta log(n) to the four medians."""
    results = []
    n = np.asarray(SIZES, dtype=float)
    for gamma, shape in FRONTS:
        group = sorted((r for r in rows if r["front"] == shape), key=lambda r: int(r["n"]))
        assert [int(r["n"]) for r in group] == list(SIZES)
        for indicator in ("hv", "r2"):
            t = np.array([float(r[indicator+"_median_cpu_ms"]) for r in group])
            beta, intercept = np.polyfit(np.log(n), np.log(t), 1)
            normalized = t / (n*np.log2(n))
            results.append({"front": shape, "gamma": gamma, "indicator": indicator,
                            "log_log_slope": float(beta), "log_intercept": float(intercept),
                            "cpu_ratio_800_to_100": float(t[-1]/t[0]),
                            "doubling_100_to_200": float(t[1]/t[0]),
                            "doubling_200_to_400": float(t[2]/t[1]),
                            "doubling_400_to_800": float(t[3]/t[2]),
                            "n_log2_n_normalized_max_to_min": float(normalized.max()/normalized.min())})
    return results


def run(output_dir):
    output_dir.mkdir(parents=True, exist_ok=True)
    sphere = sample_dtlz2_front(max(SIZES), 3, SEED)
    fronts = {shape: front_from_sphere(sphere, gamma) for gamma, shape in FRONTS}
    old = read_csv(ROOT/"reproducibility/lame-3d-20261205/lame_3d_trials.csv")
    expected_r2 = {(r["front"], int(r["n"])): float(r["r2"]) for r in old if int(r["seed"]) == SEED}
    samples, input_hashes = [], []
    for gamma, shape in FRONTS:
        points = fronts[shape]
        assert points.shape == (max(SIZES), 3) and np.isfinite(points).all()
        assert np.all(points > R2_IDEAL) and np.all(points < HV_REFERENCE)
        assert np.max(np.abs(np.sum(points**gamma, axis=1)-1)) < 3e-14
        for i, point in enumerate(points):
            samples.append({"front": shape, "gamma": gamma, "seed": SEED, "point": i,
                            "p1": point[0], "p2": point[1], "p3": point[2]})
        for n in SIZES:
            input_hashes.append({"front": shape, "n": n, "float64_le_sha256":
                                 hashlib.sha256(np.asarray(points[:n], dtype="<f8").tobytes()).hexdigest()})
    cases = [(gamma, shape, n) for gamma, shape in FRONTS for n in SIZES]
    random.Random(ORDER_SEED).shuffle(cases)
    summaries, batches, order = [], [], []
    max_difference = 0.0
    for case_index, (gamma, shape, n) in enumerate(cases):
        points = fronts[shape][:n]
        hv, independent_hv = hypervolume_3d(points), hypervolume_3d_slicing(points)
        r2 = integral_r2_3d(points)
        assert math.isclose(hv, independent_hv, rel_tol=1e-12, abs_tol=1e-14)
        max_difference = max(max_difference, abs(hv-independent_hv))
        if (shape, n) in expected_r2:
            assert math.isclose(r2, expected_r2[shape, n], rel_tol=1e-12, abs_tol=1e-14)
        functions = {"hv": lambda: hypervolume_3d(points), "r2": lambda: integral_r2_3d(points)}
        indicators = ("hv", "r2") if case_index % 2 == 0 else ("r2", "hv")
        order.append({"front": shape, "n": n, "indicators": indicators})
        measurements = {}
        for indicator in indicators:
            m = benchmark_process_cpu(functions[indicator], repeats=REPEATS,
                                      min_batch_seconds=MIN_BATCH_SECONDS)
            measurements[indicator] = m
            for batch, duration in enumerate(m.batch_cpu_nanoseconds, 1):
                batches.append({"front": shape, "gamma": gamma, "seed": SEED, "n": n,
                                "indicator": indicator, "batch": batch,
                                "calls_per_batch": m.calls_per_batch, "batch_cpu_ns": duration,
                                "cpu_ms_per_call": duration/(1e6*m.calls_per_batch)})
            print(f"{shape} n={n} {indicator}: {1000*m.median_seconds_per_call:.6f} ms", flush=True)
        hs, rs = (timing_stats(measurements[k]) for k in ("hv", "r2"))
        summaries.append({"front": shape, "gamma": gamma, "seed": SEED, "n": n,
                          "hv_reference_x": 1, "hv_reference_y": 1, "hv_reference_z": 1,
                          "r2_ideal_x": 0, "r2_ideal_y": 0, "r2_ideal_z": 0,
                          "hv": hv, "independent_hv": independent_hv, "r2": r2,
                          "timing_batches": REPEATS,
                          **{"hv_"+k: v for k, v in hs.items()},
                          **{"r2_"+k: v for k, v in rs.items()},
                          "r2_to_hv_cpu_ratio": rs["median_cpu_ms"]/hs["median_cpu_ms"]})
    shape_order = {shape: i for i, (_, shape) in enumerate(FRONTS)}
    summaries.sort(key=lambda r: (shape_order[r["front"]], r["n"]))
    for _, shape in FRONTS:
        group = [r for r in summaries if r["front"] == shape]
        assert all(a["hv"] <= b["hv"]+1e-14 and a["r2"] >= b["r2"]-1e-14
                   for a, b in zip(group, group[1:]))
    for name, rows in [("summary.csv", summaries), ("cpu_batches.csv", batches),
                       ("points.csv", samples), ("fits.csv", scaling_statistics(summaries))]:
        write_csv(output_dir/(PREFIX+name), rows)
    clock = time.get_clock_info("process_time")
    metadata = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "python": platform.python_version(), "python_implementation": platform.python_implementation(),
        "platform": platform.platform(), "machine": platform.machine(), "cpu_model": cpu_model(),
        "logical_cpu_count": os.cpu_count(), "indicator_threads": 1,
        "hardware_details": hardware_details(),
        "packages": {name: importlib.metadata.version(name) for name in ("numpy", "scipy", "mpmath", "shapely", "matplotlib")},
        "sizes": SIZES, "sampling_seed": SEED, "front_exponents": [g for g, _ in FRONTS],
        "hv_reference": HV_REFERENCE, "r2_ideal_point": R2_IDEAL,
        "sampling": "Nested prefixes of 800 sphere points from seed 20260720, with the Lame power map. All shapes share sphere points. No axis endpoints are added. The points CSV stores 800 points per shape once.",
        "r2_measure": "Unnormalised coordinate simplex integral with mass 1/2.",
        "timing_scope": "Complete Python indicator calls include input conversion, reference checks, coordinate transformation, sorting, box emission, and summation. Sampling, independent verification, warm-up, calibration, file writes, and plotting are excluded.",
        "timing_statistic": "Median per-call process CPU time across seven equal-size batches per fixed point set and indicator. Every retained batch takes at least 0.25 CPU seconds. Quartiles describe batch variation, not uncertainty over independently sampled fronts.",
        "repeats": REPEATS, "minimum_batch_seconds": MIN_BATCH_SECONDS,
        "measurement_order_seed": ORDER_SEED, "measurement_order": order,
        "clock": {"function": "time.process_time_ns", "implementation": clock.implementation,
                  "reported_resolution_seconds": clock.resolution, "monotonic": clock.monotonic},
        "scaling_fit": "Ordinary least squares of log median CPU milliseconds on log n across n=100,200,400,800. Slopes describe this finite range, not an asymptotic complexity estimate.",
        "scope_limit": "One nested sample per shape on the recorded machine, using the two Python repository implementations. This is not a comparison with optimized compiled HV libraries.",
        "checks": {"maximum_independent_hv_difference": max_difference,
                   "six_r2_values_match_previous_n100_n200": True, "nested_indicator_values_monotone": True},
        "input_hashes": input_hashes,
        "text_hash_format": "SHA-256 of UTF-8 text with LF line endings. Input hashes use little-endian float64 bytes.",
        "source_sha256": {name: hash_file(ROOT/name) for name in SOURCE_FILES},
        "output_sha256": {p.name: hash_file(p) for p in sorted(output_dir.glob(PREFIX+"*.csv"))},
    }
    (output_dir/(PREFIX+"metadata.json")).write_text(json.dumps(metadata, indent=2)+"\n", encoding="utf-8", newline="\n")
    print("Stored 2400 points, 12 result rows, 168 CPU batches, and 6 scaling fits.", flush=True)


def validate_run(directory):
    meta = json.loads((directory/(PREFIX+"metadata.json")).read_text(encoding="utf-8"))
    assert meta["sizes"] == list(SIZES) and meta["hv_reference"] == list(HV_REFERENCE)
    assert meta["r2_ideal_point"] == list(R2_IDEAL)
    for name, digest in meta["source_sha256"].items():
        assert hash_file(ROOT/name) == digest, ("source hash", name)
    for name, digest in meta["output_sha256"].items():
        assert hash_file(directory/name) == digest, ("output hash", name)
    summaries = read_csv(directory/(PREFIX+"summary.csv"))
    batches = read_csv(directory/(PREFIX+"cpu_batches.csv"))
    samples = read_csv(directory/(PREFIX+"points.csv"))
    assert len(summaries) == 12 and len(batches) == 168 and len(samples) == 2400
    sphere = sample_dtlz2_front(max(SIZES), 3, SEED)
    for gamma, shape in FRONTS:
        group = [s for s in samples if s["front"] == shape]
        assert [int(s["point"]) for s in group] == list(range(max(SIZES)))
        points = np.array([[float(s[k]) for k in ("p1", "p2", "p3")] for s in group])
        np.testing.assert_array_equal(points, front_from_sphere(sphere, gamma))
        for item in (h for h in meta["input_hashes"] if h["front"] == shape):
            digest = hashlib.sha256(np.asarray(points[:item["n"]], dtype="<f8").tobytes()).hexdigest()
            assert digest == item["float64_le_sha256"]
        previous_hv, previous_r2 = -math.inf, math.inf
        for row in (r for r in summaries if r["front"] == shape):
            n = int(row["n"])
            hv, r2 = hypervolume_3d(points[:n]), integral_r2_3d(points[:n])
            assert math.isclose(hv, float(row["hv"]), rel_tol=1e-12, abs_tol=1e-14)
            assert math.isclose(hv, hypervolume_3d_slicing(points[:n]), rel_tol=1e-12, abs_tol=1e-14)
            assert math.isclose(r2, float(row["r2"]), rel_tol=1e-12, abs_tol=1e-14)
            assert hv >= previous_hv-1e-14 and r2 <= previous_r2+1e-14
            previous_hv, previous_r2 = hv, r2
    for row in summaries:
        for indicator in ("hv", "r2"):
            group = [b for b in batches if (b["front"], b["n"], b["indicator"]) == (row["front"], row["n"], indicator)]
            assert len(group) == REPEATS and len({b["calls_per_batch"] for b in group}) == 1
            ms = []
            for b in group:
                assert int(b["calls_per_batch"]) > 0 and int(b["batch_cpu_ns"]) >= math.ceil(MIN_BATCH_SECONDS*1e9)
                value = int(b["batch_cpu_ns"])/(1e6*int(b["calls_per_batch"]))
                assert math.isclose(value, float(b["cpu_ms_per_call"]), rel_tol=1e-14)
                ms.append(value)
            stats = dict(median=np.median(ms), q25=np.quantile(ms, .25), q75=np.quantile(ms, .75), minimum=min(ms), maximum=max(ms))
            for key, value in stats.items():
                assert math.isclose(value, float(row[f"{indicator}_{key}_cpu_ms"]), rel_tol=1e-14)
    for actual, expected in zip(scaling_statistics(summaries), read_csv(directory/(PREFIX+"fits.csv"))):
        for key, value in actual.items():
            assert (value == expected[key] if isinstance(value, str) else math.isclose(value, float(expected[key]), rel_tol=1e-12, abs_tol=1e-14))
    return summaries, samples


def check_results(actual_dir, expected_dir):
    actual, samples = validate_run(actual_dir)
    expected, expected_samples = validate_run(expected_dir)
    assert samples == expected_samples, "sampled points differ"
    for a, b in zip(actual, expected):
        for key in a:
            if "cpu" in key:
                continue
            try:
                av, bv = float(a[key]), float(b[key])
            except ValueError:
                assert a[key] == b[key], key
            else:
                assert math.isclose(av, bv, rel_tol=1e-10, abs_tol=1e-12), key
    print("Verified all 2400 points and 12 HV/R2 result rows. Both runs have 168 valid CPU batches and consistent hashes. Timings and fitted slopes may vary.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=Path("reproduced/lame-scaling"))
    parser.add_argument("--check-against", type=Path)
    parser.add_argument("--validate-only", action="store_true")
    args = parser.parse_args()
    if not args.validate_only:
        run(args.output_dir)
    validate_run(args.output_dir)
    if args.check_against:
        check_results(args.output_dir, args.check_against)


if __name__ == "__main__":
    main()
