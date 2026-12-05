"""Time the CCCG 2012 HV4D signed-box sweep on 4-D Lame superspheres.

The three front exponents are 1/2, 1, and 2. HV uses reference (1,1,1,1).
R2 uses ideal (0,0,0,0) and unnormalised coordinate simplex measure of mass 1/6.
All sizes are nested prefixes of one sample per front. The 3-D results and the
historical nested 4-D implementation remain unchanged.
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
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from benchmark_integral_r2_dtlz2 import sample_dtlz2_front
from benchmark_lame_3d import FRONTS, hash_file, write_csv
from benchmark_lame_hv_r2 import MIN_BATCH_SECONDS, REPEATS, cpu_model, read_csv, timing_stats
from benchmark_lame_scaling import hardware_details
from integral_r2_perspective import benchmark_process_cpu
from integral_r2_hv4d_2012 import hypervolume_4d, integral_r2_4d
from integral_r2_tree_free_4d import integral_r2_4d as nested_r2

ROOT = Path(__file__).resolve().parent
SIZES = (100, 200, 400, 800)
SEED = 20260721
ORDER_SEED = 20261205
HV_REFERENCE = (1.,)*4
R2_IDEAL = (0.,)*4
PREFIX = "lame_4d_scaling_"
SOURCE_FILES = (
    "benchmark_lame_4d_scaling.py", "plot_lame_4d_scaling.py", "integral_r2_hv4d_2012.py",
    "test_hv4d_2012.py", "test_lame_4d.py", "benchmark_lame_scaling.py",
    "benchmark_lame_hv_r2.py", "benchmark_lame_3d.py", "benchmark_integral_r2_dtlz2.py",
    "integral_r2_tree_free_4d.py", "integral_r2_perspective.py", "requirements-lame-scaling.txt",
    "requirements-lame.txt", "requirements-verification.txt", "integral_r2_4d_dtlz2_cpu_v20260717_045005.csv",
)


def front_from_sphere_4d(sphere, gamma):
    sphere = np.asarray(sphere, dtype=float)
    if not math.isfinite(gamma) or gamma <= 0:
        raise ValueError("gamma must be positive and finite")
    if (sphere.ndim != 2 or sphere.shape[1] != 4 or not np.isfinite(sphere).all()
            or (sphere < 0).any() or not np.allclose(np.sum(sphere*sphere,axis=1),1,atol=2e-14,rtol=0)):
        raise ValueError("expected nonnegative points on the four-dimensional unit sphere")
    return sphere**(2./gamma)


def hypervolume_4d_grid(points, reference=HV_REFERENCE):
    """Independent untimed x sweep over a compressed yz grid of w heights.

This direct geometric check does not use either box emitter. It has O(n^3)
worst-case work in vectorized grid updates and O(n^2) grid memory.
"""
    p = np.asarray(points,dtype=float)
    if p.size == 0:
        return 0.
    ref = np.asarray(reference,dtype=float)
    if p.ndim != 2 or p.shape[1] != 4 or ref.shape != (4,):
        raise ValueError("expected four-dimensional points and reference")
    if not np.isfinite(p).all() or not np.isfinite(ref).all() or np.any(p>ref):
        raise ValueError("expected finite points weakly better than the reference")
    p = p[np.all(p<ref,axis=1)]
    if len(p) == 0:
        return 0.
    ys=np.unique(np.append(p[:,1],ref[1]))
    zs=np.unique(np.append(p[:,2],ref[2]))
    areas=np.diff(ys)[:,None]*np.diff(zs)[None,:]
    height=np.full(areas.shape,ref[3])
    yrank={v:i for i,v in enumerate(ys)}
    zrank={v:i for i,v in enumerate(zs)}
    increments, volumes = [], []
    previous_x=float(np.min(p[:,0]))
    section=0.
    for x,y,z,w in p[np.argsort(p[:,0],kind="stable")]:
        volumes.append((x-previous_x)*section)
        iy,iz=yrank[y],zrank[z]
        region=height[iy:,iz:]
        increments.append(float(np.sum(areas[iy:,iz:]*np.maximum(region-w,0.))))
        np.minimum(region,w,out=region)
        section=math.fsum(increments)
        previous_x=x
    volumes.append((ref[0]-previous_x)*section)
    return math.fsum(volumes)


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
            normalized = t / (n*n)
            results.append({"front": shape, "gamma": gamma, "indicator": indicator,
                            "log_log_slope": float(beta), "log_intercept": float(intercept),
                            "cpu_ratio_800_to_100": float(t[-1]/t[0]),
                            "doubling_100_to_200": float(t[1]/t[0]),
                            "doubling_200_to_400": float(t[2]/t[1]),
                            "doubling_400_to_800": float(t[3]/t[2]),
                            "n_squared_normalized_max_to_min": float(normalized.max()/normalized.min())})
    return results


def run(output_dir):
    output_dir.mkdir(parents=True, exist_ok=True)
    sphere = sample_dtlz2_front(max(SIZES), 4, SEED)
    fronts = {shape: front_from_sphere_4d(sphere, gamma) for gamma, shape in FRONTS}
    old = read_csv(ROOT/"integral_r2_4d_dtlz2_cpu_v20260717_045005.csv")
    expected_r2 = {("concave", int(r["n"])): float(r["r2"]) for r in old}
    samples, input_hashes = [], []
    for gamma, shape in FRONTS:
        points = fronts[shape]
        assert points.shape == (max(SIZES), 4) and np.isfinite(points).all()
        assert np.all(points > R2_IDEAL) and np.all(points < HV_REFERENCE)
        assert np.max(np.abs(np.sum(points**gamma, axis=1)-1)) < 3e-14
        for i, point in enumerate(points):
            samples.append({"front": shape, "gamma": gamma, "seed": SEED, "point": i,
                            "p1": point[0], "p2": point[1], "p3": point[2], "p4": point[3]})
        for n in SIZES:
            input_hashes.append({"front": shape, "n": n, "float64_le_sha256":
                                 hashlib.sha256(np.asarray(points[:n], dtype="<f8").tobytes()).hexdigest()})
    cases = [(gamma, shape, n) for gamma, shape in FRONTS for n in SIZES]
    random.Random(ORDER_SEED).shuffle(cases)
    summaries, batches, order = [], [], []
    max_difference = 0.0
    max_r2_difference = 0.0
    for case_index, (gamma, shape, n) in enumerate(cases):
        points = fronts[shape][:n]
        print(f"Checking {shape} n={n}", flush=True)
        hv, independent_hv = hypervolume_4d(points), hypervolume_4d_grid(points)
        r2 = integral_r2_4d(points)
        independent_r2 = nested_r2(points)
        assert math.isclose(r2, independent_r2, rel_tol=1e-10, abs_tol=1e-12)
        max_r2_difference = max(max_r2_difference, abs(r2-independent_r2))
        assert math.isclose(hv, independent_hv, rel_tol=1e-12, abs_tol=1e-14)
        max_difference = max(max_difference, abs(hv-independent_hv))
        if (shape, n) in expected_r2:
            assert math.isclose(r2, expected_r2[shape, n], rel_tol=1e-12, abs_tol=1e-14)
        functions = {"hv": lambda: hypervolume_4d(points), "r2": lambda: integral_r2_4d(points)}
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
                          "hv_reference_x": 1, "hv_reference_y": 1, "hv_reference_z": 1, "hv_reference_w": 1,
                          "r2_ideal_x": 0, "r2_ideal_y": 0, "r2_ideal_z": 0, "r2_ideal_w": 0,
                          "hv": hv, "independent_hv": independent_hv, "r2": r2, "nested_r2": independent_r2,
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
        "dimensions": 4, "sizes": SIZES, "sampling_seed": SEED, "front_exponents": [g for g, _ in FRONTS],
        "hv_reference": HV_REFERENCE, "r2_ideal_point": R2_IDEAL,
        "sampling": "Nested prefixes of 800 sphere points from seed 20260721, with the Lame power map. All shapes share sphere points. No axis endpoints are added. The points CSV stores 800 points per shape once.",
        "r2_measure": "Unnormalised coordinate simplex integral with mass 1/6.",
        "timing_scope": "Complete Python indicator calls include input conversion, reference checks, coordinate transformation, sorting, box emission, and summation. Sampling, independent verification, warm-up, calibration, file writes, and plotting are excluded.",
        "timing_statistic": "Median per-call process CPU time across seven equal-size batches per fixed point set and indicator. Every retained batch takes at least 0.25 CPU seconds. Quartiles describe batch variation, not uncertainty over independently sampled fronts.",
        "repeats": REPEATS, "minimum_batch_seconds": MIN_BATCH_SECONDS,
        "measurement_order_seed": ORDER_SEED, "measurement_order": order,
        "clock": {"function": "time.process_time_ns", "implementation": clock.implementation,
                  "reported_resolution_seconds": clock.resolution, "monotonic": clock.monotonic},
        "scaling_fit": "Ordinary least squares of log median CPU milliseconds on log n across n=100,200,400,800. Slopes describe this finite range, not an asymptotic complexity estimate.",
        "algorithm": "New Python signed-box adaptation of Algorithms 1--4 of Guerreiro, Fonseca, and Emmerich, CCCG 2012. Both HV and R2 use the same O(n^2) signed contribution sweep. The R2 input domain here is strictly positive finite losses with finite reciprocals.",
        "algorithm_source": "https://2012.cccg.ca/papers/paper70.pdf",
        "scope_limit": "One nested sample per shape on the recorded machine, using the two Python repository implementations. This is not a comparison with optimized compiled HV libraries.",
        "checks": {"maximum_independent_hv_difference": max_difference,
                   "maximum_nested_r2_difference": max_r2_difference,
                   "two_concave_r2_values_match_previous_n100_n200": True, "nested_indicator_values_monotone": True},
        "input_hashes": input_hashes,
        "text_hash_format": "SHA-256 of UTF-8 text with LF line endings. Input hashes use little-endian float64 bytes.",
        "source_sha256": {name: hash_file(ROOT/name) for name in SOURCE_FILES},
        "output_sha256": {p.name: hash_file(p) for p in sorted(output_dir.glob(PREFIX+"*.csv"))},
    }
    (output_dir/(PREFIX+"metadata.json")).write_text(json.dumps(metadata, indent=2)+"\n", encoding="utf-8", newline="\n")
    print("Stored 2400 points, 12 result rows, 168 CPU batches, and 6 scaling fits.", flush=True)


def validate_run(directory, recompute_values=False):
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
    sphere = sample_dtlz2_front(max(SIZES), 4, SEED)
    for gamma, shape in FRONTS:
        group = [s for s in samples if s["front"] == shape]
        assert [int(s["point"]) for s in group] == list(range(max(SIZES)))
        points = np.array([[float(s[k]) for k in ("p1", "p2", "p3", "p4")] for s in group])
        np.testing.assert_array_equal(points, front_from_sphere_4d(sphere, gamma))
        for item in (h for h in meta["input_hashes"] if h["front"] == shape):
            digest = hashlib.sha256(np.asarray(points[:item["n"]], dtype="<f8").tobytes()).hexdigest()
            assert digest == item["float64_le_sha256"]
        previous_hv, previous_r2 = -math.inf, math.inf
        for row in (r for r in summaries if r["front"] == shape):
            n = int(row["n"])
            hv, r2 = float(row["hv"]), float(row["r2"])
            assert math.isclose(hv, float(row["independent_hv"]), rel_tol=1e-12, abs_tol=1e-14)
            assert math.isclose(r2, float(row["nested_r2"]), rel_tol=1e-10, abs_tol=1e-12)
            if recompute_values:
                assert math.isclose(hv, hypervolume_4d(points[:n]), rel_tol=1e-12, abs_tol=1e-14)
                assert math.isclose(hv, hypervolume_4d_grid(points[:n]), rel_tol=1e-12, abs_tol=1e-14)
                assert math.isclose(r2, integral_r2_4d(points[:n]), rel_tol=1e-10, abs_tol=1e-12)
                assert math.isclose(r2, nested_r2(points[:n]), rel_tol=1e-10, abs_tol=1e-12)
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
    parser.add_argument("--output-dir", type=Path, default=Path("reproduced/lame-4d-scaling"))
    parser.add_argument("--check-against", type=Path)
    parser.add_argument("--validate-only", action="store_true")
    parser.add_argument("--recompute-values", action="store_true")
    args = parser.parse_args()
    if not args.validate_only:
        run(args.output_dir)
    validate_run(args.output_dir, recompute_values=args.recompute_values)
    if args.check_against:
        check_results(args.output_dir, args.check_against)


if __name__ == "__main__":
    main()
