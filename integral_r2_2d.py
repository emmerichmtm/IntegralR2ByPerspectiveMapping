"""Two independent binary64 evaluators for continuous integral R2 in 2-D.

``integral_r2_2d_perspective`` uses reciprocal boxes and the perspective
Jacobian. ``integral_r2_2d_neighbors`` implements the adjacent-neighbour
integration formula of Schaepermeier and Kerschke. Both return the
unnormalised simplex integral; in two objectives this is also the uniform
weight average because Delta_1 has length one.
"""

from __future__ import annotations

from math import fsum, inf, isfinite
from typing import Iterable, Iterator

Point2 = tuple[float, float]
Box2 = tuple[Point2, Point2]


def _validated_points(points: Iterable[Iterable[float]]) -> list[Point2]:
    data = [tuple(map(float, point)) for point in points]
    if not data or any(len(point) != 2 for point in data):
        raise ValueError("expected a nonempty set of two-dimensional points")
    if any(any(not isfinite(x) or x < 0.0 for x in point) for point in data):
        raise ValueError("loss coordinates must be finite and nonnegative")
    return data  # type: ignore[return-value]


def _reciprocal(x: float) -> float:
    return inf if x == 0.0 else 1.0 / x


def _mu2(box: Box2) -> float:
    """Integral of (x1+x2)^-3 over a box away from the origin."""
    lo, hi = box
    terms: list[float] = []
    for mask in range(4):
        s = sum(hi[j] if mask >> j & 1 else lo[j] for j in range(2))
        if s == 0.0:
            raise ValueError("box touches the singular origin")
        if s < inf:  # a corner containing +infinity contributes exactly zero
            terms.append((-1.0 if mask.bit_count() & 1 else 1.0) / s)
    return fsum(terms) / 2.0


def _outside(box: Box2, anchor_corner: Point2) -> Iterator[Box2]:
    """First-exceedance partition of ``box \\ [0, anchor_corner]``."""
    (lx, ly), (hx, hy) = box
    pieces = (
        ((max(lx, anchor_corner[0]), ly), (hx, hy)),
        ((lx, max(ly, anchor_corner[1])), (min(hx, anchor_corner[0]), hy)),
    )
    for lo, hi in pieces:
        if lo[0] < hi[0] and lo[1] < hi[1]:
            yield lo, hi


def _emit_union_strips(corners: list[Point2]) -> Iterator[Box2]:
    """Emit disjoint vertical strips for a union of anchored rectangles."""
    max_height_at_x: dict[float, float] = {}
    for x, y in corners:
        max_height_at_x[x] = max(y, max_height_at_x.get(x, 0.0))

    xs = sorted(max_height_at_x)
    suffix_height = [0.0] * len(xs)
    height = 0.0
    for i in range(len(xs) - 1, -1, -1):
        height = max(height, max_height_at_x[xs[i]])
        suffix_height[i] = height

    x_lo = 0.0
    for x_hi, y_hi in zip(xs, suffix_height):
        if x_lo < x_hi and y_hi > 0.0:
            yield (x_lo, 0.0), (x_hi, y_hi)
        x_lo = x_hi


def _single_point_r2(point: Point2) -> float:
    a, b = point
    return 0.0 if a + b == 0.0 else (a * a + a * b + b * b) / (2.0 * (a + b))


def integral_r2_2d_perspective(points: Iterable[Iterable[float]]) -> float:
    """Compute integral R2 from a reciprocal-box strip decomposition."""
    data = _validated_points(points)
    anchor = tuple(max(point[j] for point in data) for j in range(2))
    anchor_corner = tuple(_reciprocal(x) for x in anchor)
    corners = [tuple(_reciprocal(x) for x in point) for point in data]

    gain = fsum(
        _mu2(piece)
        for box in _emit_union_strips(corners)  # type: ignore[arg-type]
        for piece in _outside(box, anchor_corner)  # type: ignore[arg-type]
    )
    return fsum((_single_point_r2(anchor), -gain))  # type: ignore[arg-type]


def _nondominated_order(points: Iterable[Iterable[float]]) -> list[Point2]:
    """Return unique nondominated points ordered by increasing first loss."""
    ordered = sorted(set(_validated_points(points)))
    result: list[Point2] = []
    best_second = inf
    for first, second in ordered:
        if second < best_second:
            result.append((first, second))
            best_second = second
    return result


def integral_r2_2d_neighbors(points: Iterable[Iterable[float]]) -> float:
    """Adjacent-neighbour formula of Schaepermeier and Kerschke."""
    front = _nondominated_order(points)
    if front[0] == (0.0, 0.0):
        return 0.0

    contributions: list[float] = []
    for i, (a, b) in enumerate(front):
        left = b / (front[i + 1][0] + b) if i + 1 < len(front) else 0.0
        right = front[i - 1][1] / (a + front[i - 1][1]) if i else 1.0
        switch = b / (a + b)
        contributions.append(
            b * ((switch - left) - 0.5 * (switch * switch - left * left))
            + 0.5 * a * (right * right - switch * switch)
        )
    return fsum(contributions)


if __name__ == "__main__":
    example = [(5.0, 5.0), (4.0, 6.0), (2.0, 7.0), (7.0, 4.0)]
    a = integral_r2_2d_perspective(example)
    b = integral_r2_2d_neighbors(example)
    print(f"perspective = {a:.15g}")
    print(f"neighbors   = {b:.15g}")
    print(f"difference  = {abs(a - b):.3e}")
