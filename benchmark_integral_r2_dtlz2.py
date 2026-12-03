"""Reproduce 2-D verification and DTLZ2 process-CPU timing tables."""

from __future__ import annotations

import csv
import platform
import statistics
import time
from pathlib import Path
from typing import Callable, Iterable

import numpy as np

from integral_r2_2d import (
    integral_r2_2d_neighbors,
    integral_r2_2d_perspective,
)
from integral_r2_tree_free import integral_r2_3d
from integral_r2_tree_free_4d import integral_r2_4d

SEED = 20260717
SIZES = (20, 50, 100, 200, 500)


def sample_dtlz2_front(n: int, objectives: int, seed: int) -> np.ndarray:
    """Sample the positive-orthant unit sphere, the DTLZ2 Pareto front."""
    rng = np.random.default_rng(seed)
    front = np.abs(rng.standard_normal((n, objectives)))
    front /= np.linalg.norm(front, axis=1, keepdims=True)
    return front


def median_process_cpu_seconds(
    function: Callable[[Iterable[Iterable[float]]], float],
    points: np.ndarray,
    *,
    trials: int,
    target_seconds: float = 0.10,
) -> tuple[float, float]:
    """Return median process CPU seconds per call after adaptive batching."""
    loops = 1
    value = function(points)
    while loops < 1_048_576:
        start = time.process_time_ns()
        for _ in range(loops):
            value = function(points)
        elapsed = (time.process_time_ns() - start) * 1e-9
        if elapsed >= target_seconds:
            break
        loops *= 2

    observations: list[float] = []
    for _ in range(trials):
        start = time.process_time_ns()
        for _ in range(loops):
            value = function(points)
        observations.append((time.process_time_ns() - start) * 1e-9 / loops)
    return statistics.median(observations), value


def verification_2d() -> list[dict[str, object]]:
    cases: list[tuple[str, np.ndarray]] = [
        ("single_point", np.array([[2.0, 1.0]])),
        (
            "four_point_regression",
            np.array([[5.0, 5.0], [4.0, 6.0], [2.0, 7.0], [7.0, 4.0]]),
        ),
    ]
    full = sample_dtlz2_front(128, 2, SEED + 2)
    cases.extend((f"DTLZ2_{n}", full[:n]) for n in (8, 32, 128))

    rows: list[dict[str, object]] = []
    for name, points in cases:
        perspective = integral_r2_2d_perspective(points)
        neighbours = integral_r2_2d_neighbors(points)
        rows.append(
            {
                "instance": name,
                "n": len(points),
                "perspective_r2": perspective,
                "neighbor_r2": neighbours,
                "absolute_difference": abs(perspective - neighbours),
            }
        )
    return rows


def dtlz2_cpu_rows(objectives: int) -> list[dict[str, object]]:
    function = integral_r2_3d if objectives == 3 else integral_r2_4d
    trials = 7 if objectives == 3 else 5
    full = sample_dtlz2_front(max(SIZES), objectives, SEED + objectives)
    rows: list[dict[str, object]] = []
    for n in SIZES:
        seconds, value = median_process_cpu_seconds(function, full[:n], trials=trials)
        rows.append(
            {
                "objectives": objectives,
                "n": n,
                "r2": value,
                "median_process_cpu_milliseconds": 1000.0 * seconds,
            }
        )
    return rows


def write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    out = Path(__file__).resolve().parent
    rows2 = verification_2d()
    rows3 = dtlz2_cpu_rows(3)
    rows4 = dtlz2_cpu_rows(4)
    write_csv(out / "integral_r2_2d_verification_v20260717_045005.csv", rows2)
    write_csv(out / "integral_r2_3d_dtlz2_cpu_v20260717_045005.csv", rows3)
    write_csv(out / "integral_r2_4d_dtlz2_cpu_v20260717_045005.csv", rows4)

    print(f"Python {platform.python_version()}; NumPy {np.__version__}; {platform.platform()}")
    print("\n2-D verification")
    print("instance,n,perspective,neighbors,abs_diff")
    for row in rows2:
        print(
            f"{row['instance']},{row['n']},{row['perspective_r2']:.15g},"
            f"{row['neighbor_r2']:.15g},{row['absolute_difference']:.3e}"
        )

    for objectives, rows in ((3, rows3), (4, rows4)):
        print(f"\n{objectives}-D DTLZ2 process CPU timing")
        print("n,r2,median_cpu_ms")
        for row in rows:
            print(
                f"{row['n']},{row['r2']:.14g},"
                f"{row['median_process_cpu_milliseconds']:.9f}"
            )


if __name__ == "__main__":
    main()
