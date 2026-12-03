"""Reproduce the compact 3-D subdivision checks and simple 4-D timings.

Dependencies for the independent 3-D subdivision check: NumPy and Shapely.
All reported times are median wall-clock times measured with perf_counter().
They are implementation checks, not hardware-independent performance claims.
"""

from __future__ import annotations

import csv
import gc
import platform
from math import prod
from pathlib import Path
from statistics import median
from time import perf_counter

import numpy as np

from integral_r2_tree_free import emit_boxes_3d, integral_r2_3d
from integral_r2_tree_free_4d import (
    emit_boxes_4d,
    integral_r2_4d,
    simplex_front_4d,
)
from r2_subdivision3d import exact_r2_3d


FRONTS_3D = [
    (
        "three_point_front",
        np.array(
            [
                [0.30, 1.20, 1.00],
                [0.65, 0.70, 0.85],
                [1.10, 0.40, 0.55],
            ]
        ),
    ),
    (
        "four_point_front",
        np.array(
            [
                [0.30, 1.20, 1.00],
                [0.65, 0.70, 0.85],
                [1.10, 0.40, 0.55],
                [0.95, 0.95, 0.25],
            ]
        ),
    ),
    (
        "five_point_front",
        np.array(
            [
                [0.25, 1.40, 1.10],
                [0.40, 1.05, 0.95],
                [0.72, 0.74, 0.82],
                [1.04, 0.55, 0.60],
                [1.20, 0.35, 0.45],
            ]
        ),
    ),
    (
        "seven_point_example",
        np.array(
            [
                [1.0, 6.0, 4.0],
                [3.0, 5.0, 1.0],
                [4.0, 4.0, 6.0],
                [5.0, 2.0, 3.0],
                [6.0, 1.0, 5.0],
                [1.0, 3.0, 7.0],
                [2.0, 2.0, 8.0],
            ]
        ),
    ),
]


def median_seconds(function, *, repeats: int, number: int = 1) -> float:
    """Return median elapsed seconds per call after one warm-up call."""
    function()
    samples: list[float] = []
    for _ in range(repeats):
        start = perf_counter()
        for _ in range(number):
            function()
        samples.append((perf_counter() - start) / number)
    return median(samples)


def benchmark_3d() -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for name, points in FRONTS_3D:
        perspective = integral_r2_3d(points)
        start = perf_counter()
        subdivision = exact_r2_3d(points)
        subdivision_seconds = perf_counter() - start
        reciprocal = [tuple(1.0 / x for x in point) for point in points]
        boxes = list(emit_boxes_3d(reciprocal))

        perspective_seconds = median_seconds(
            lambda: integral_r2_3d(points), repeats=7, number=250
        )

        rows.append(
            {
                "instance": name,
                "n": len(points),
                "emitted_boxes": len(boxes),
                "arrangement_lines": subdivision.num_lines,
                "subdivision_cells": subdivision.num_cells,
                "perspective_r2": perspective,
                "subdivision_r2": subdivision.value,
                "absolute_difference": abs(perspective - subdivision.value),
                "perspective_milliseconds": 1000.0 * perspective_seconds,
                "subdivision_seconds": subdivision_seconds,
            }
        )
    return rows


def original_3d_example() -> tuple[list[tuple], float]:
    points = FRONTS_3D[-1][1]
    boxes = list(emit_boxes_3d([tuple(float(x) for x in p) for p in points]))
    volume = sum(prod(hi[j] - lo[j] for j in range(3)) for lo, hi in boxes)
    return boxes, volume


def benchmark_4d() -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for n, repeats in ((16, 7), (32, 7), (64, 5)):
        front = simplex_front_4d(n, 1000 + n)
        corners = [tuple(1.0 / x for x in p) for p in front]
        boxes = sum(1 for _ in emit_boxes_4d(corners))
        value = integral_r2_4d(front)
        seconds = median_seconds(
            lambda: integral_r2_4d(front), repeats=repeats, number=1
        )
        rows.append(
            {
                "n": n,
                "emitted_boxes": boxes,
                "r2": value,
                "median_milliseconds": 1000.0 * seconds,
            }
        )
    return rows


def write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    out_dir = Path(__file__).resolve().parent
    rows3 = benchmark_3d()
    rows4 = benchmark_4d()
    write_csv(out_dir / "integral_r2_3d_results_v20260716_125806.csv", rows3)
    write_csv(out_dir / "integral_r2_4d_timings_v20260716_125806.csv", rows4)

    print(f"Python {platform.python_version()} on {platform.platform()}")
    print("\n3-D perspective/subdivision comparison")
    print("instance,n,boxes,cells,lines,perspective,subdivision,abs_diff,perspective_ms,subdivision_s")
    for row in rows3:
        print(
            f"{row['instance']},{row['n']},{row['emitted_boxes']},"
            f"{row['subdivision_cells']},{row['arrangement_lines']},"
            f"{row['perspective_r2']:.15g},{row['subdivision_r2']:.15g},"
            f"{row['absolute_difference']:.3e},"
            f"{row['perspective_milliseconds']:.6f},"
            f"{row['subdivision_seconds']:.6f}"
        )

    boxes, volume = original_3d_example()
    print(f"\nPublished 3-D example: {len(boxes)} boxes, hypervolume {volume:.1f}")
    for index, (lo, hi) in enumerate(boxes, 1):
        box_volume = prod(hi[j] - lo[j] for j in range(3))
        print(f"{index:2d}: {lo} -> {hi}, volume={box_volume:g}")

    print("\nSimple nested 4-D sweep")
    print("n,boxes,r2,median_ms")
    for row in rows4:
        print(
            f"{row['n']},{row['emitted_boxes']},{row['r2']:.14g},"
            f"{row['median_milliseconds']:.6f}"
        )


if __name__ == "__main__":
    main()
