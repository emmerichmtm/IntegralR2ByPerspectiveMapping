"""Regenerate the recovered comparison tables and check their numerical values."""
from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import platform
import re

import numpy as np
import shapely

from benchmark_integral_r2_dtlz2 import (
    SEED, SIZES, dtlz2_cpu_rows, verification_2d, write_csv,
)
from benchmark_integral_r2_3d_subdivision import (
    benchmark_3d, benchmark_4d, original_3d_example,
)

ROOT = Path(__file__).resolve().parent
DTLZ_FILES = (
    "integral_r2_2d_verification_v20260717_045005.csv",
    "integral_r2_3d_dtlz2_cpu_v20260717_045005.csv",
    "integral_r2_4d_dtlz2_cpu_v20260717_045005.csv",
)
SUBDIVISION_FILE = "integral_r2_3d_subdivision_results.csv"
SIMPLEX_FILE = "integral_r2_4d_simplex_results.csv"
TIMING_COLUMNS = {"median_process_cpu_milliseconds", "perspective_milliseconds",
                  "subdivision_seconds", "median_milliseconds"}


def compare_rows(rows, reference, name):
    if len(rows) != len(reference):
        raise ValueError(f"{name}: the number of rows differs")
    maximum_difference = 0.0
    for actual, expected in zip(rows, reference):
        for column, value in expected.items():
            if column in TIMING_COLUMNS:
                current = float(actual[column])
                if not math.isfinite(current) or current <= 0:
                    raise ValueError(f"{name}: invalid timing in {column}")
            elif column == "instance":
                if str(actual[column]) != value:
                    raise ValueError(f"{name}: the instance names differ")
            else:
                current, baseline = float(actual[column]), float(value)
                if not math.isfinite(current) or not math.isclose(current, baseline, rel_tol=1e-10, abs_tol=1e-12):
                    raise ValueError(f"{name}: {column} differs from the reference")
                maximum_difference = max(maximum_difference, abs(current - baseline))
    return {"file": name, "rows": len(rows), "maximum_absolute_numerical_difference": maximum_difference}


def run(output_dir, suite):
    output_dir = Path(output_dir).resolve()
    if output_dir == ROOT:
        raise ValueError("Choose a separate output directory to preserve the reference files")
    output_dir.mkdir(parents=True, exist_ok=True)
    results = []
    jobs = [(DTLZ_FILES[0], verification_2d),
            (DTLZ_FILES[1], lambda: dtlz2_cpu_rows(3)),
            (DTLZ_FILES[2], lambda: dtlz2_cpu_rows(4))]
    if suite == "all":
        jobs.append((SUBDIVISION_FILE, benchmark_3d))
    for name, generate in jobs:
        print(f"Reproducing {name}.", flush=True)
        rows = generate()
        with (ROOT / name).open(newline="", encoding="utf-8") as stream:
            reference = list(csv.DictReader(stream))
        result = compare_rows(rows, reference, name)
        write_csv(output_dir / name, rows)
        results.append(result)
    extra = {}
    if suite == "all":
        print("Reproducing the three four-dimensional simplex examples.", flush=True)
        text = (ROOT / "three_dimensional_subdivision_output.txt").read_text(encoding="utf-8")
        lines = text.split("Simple nested 4-D sweep\n", 1)[1].strip().splitlines()[1:]
        reference = [dict(zip(["n", "emitted_boxes", "r2", "median_milliseconds"], line.split(","))) for line in lines]
        rows = benchmark_4d()
        results.append(compare_rows(rows, reference, SIMPLEX_FILE))
        write_csv(output_dir / SIMPLEX_FILE, rows)
        boxes, volume = original_3d_example()
        if len(boxes) != 11 or volume != 128.0:
            raise ValueError("The published seven-point decomposition differs")
        extra["seven_point_example"] = {"box_count": len(boxes), "hypervolume": volume,
                                        "boxes": [{"lower": lo, "upper": hi} for lo, hi in boxes]}
    source_names = ["integral_r2_2d.py", "integral_r2_tree_free.py", "integral_r2_tree_free_4d.py",
                    "r2_subdivision3d.py", "benchmark_integral_r2_dtlz2.py",
                    "benchmark_integral_r2_3d_subdivision.py", "reproduce_comparison_tables.py",
                    "integral_r2_3d.py", "integral_r2_4d.py", "benchmark_dtlz2.py"]
    metadata = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(), "suite": suite,
        "python": platform.python_version(), "platform": platform.platform(),
        "processor": platform.processor(), "numpy": np.__version__, "shapely": shapely.__version__,
        "geos": shapely.geos_version_string,
        "source_sha256": {name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest() for name in source_names},
        "reference_sha256": {name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest() for name in [*DTLZ_FILES, SUBDIVISION_FILE, "three_dimensional_subdivision_output.txt"]},
        "comparison_tolerances": {"relative": 1e-10, "absolute": 1e-12},
        "dtlz2_sampling": {"base_seed": SEED, "seed_rule": "base seed plus dimension", "sizes": list(SIZES), "prefix_samples": True},
        "dtlz2_timing": {"clock": "time.process_time_ns", "calibration_target_cpu_seconds": 0.1,
                         "repeats_3d": 7, "repeats_4d": 5, "statistic": "median CPU seconds per full evaluator call"},
        "subdivision_timing": {"clock": "time.perf_counter", "kind": "elapsed wall time",
                               "perspective_batches": 7, "calls_per_batch": 250,
                               "subdivision_calls": 1},
        "simplex_4d_sampling": {"sizes": [16, 32, 64], "seed_rule": "1000 plus sample size"},
        "simplex_4d_timing": {"clock": "time.perf_counter", "kind": "elapsed wall time", "repeats": [7, 7, 5]},
        "comparisons": results, **extra,
    }
    (output_dir / "comparison_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(f"Verified {sum(item['rows'] for item in results)} numerical comparison rows. Timings are recorded separately from the archived reference measurements.")
    return metadata


def main(default_suite="all"):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=Path("reproduced"))
    parser.add_argument("--suite", choices=["dtlz2", "all"], default=default_suite)
    args = parser.parse_args()
    run(args.output_dir, args.suite)


if __name__ == "__main__":
    main()
