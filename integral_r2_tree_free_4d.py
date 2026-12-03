"""Simple nested tree-free 4-D integral R2 evaluator (binary64).

The outer q4 sweep repeatedly calls the array-only 3-D box emitter.  For each
q4 slab it obtains the current 3-D reciprocal-box union, records its ordinary
3-D hypervolume and change when finite, and extrudes every 3-D box through the
slab.  The resulting 4-D boxes are integrated with the 16-corner formula.  The
implementation intentionally rebuilds each 3-D cross-section and has the
conservative O(n^2 log n) worst-case bound analysed in the manuscript.
"""

from math import fsum, inf, isfinite, prod
from typing import Iterable, Iterator

Point3 = tuple[float, float, float]
Point4 = tuple[float, float, float, float]
Box3 = tuple[Point3, Point3]
Box4 = tuple[Point4, Point4]
Sweep4 = tuple[float, float, list[Box3], float, float | None]


def mu4(box: Box4) -> float:
    """Weighted measure integral_box (x1+...+x4)^-5 dx."""
    lo, hi = box
    terms = []
    for mask in range(16):
        s = sum(hi[j] if mask >> j & 1 else lo[j] for j in range(4))
        if s == 0.0:
            raise ValueError("box touches the singular origin")
        if isfinite(s):  # a corner containing +inf contributes exactly zero
            terms.append((-1.0 if mask.bit_count() & 1 else 1.0) / s)
    return fsum(terms) / 24.0


def outside(box: Box4, u: Point4) -> Iterator[Box4]:
    """Emit the at most four boxes in box \\ [0,u]."""
    lo, hi = box
    for j in range(4):
        a, b = list(lo), list(hi)
        for k in range(j):
            b[k] = min(b[k], u[k])
        a[j] = max(a[j], u[j])
        if all(a[k] < b[k] for k in range(4)):
            yield tuple(a), tuple(b)  # type: ignore[return-value]


def emit_boxes_3d(corners: list[Point3]) -> Iterator[Box3]:
    """Disjoint array-only decomposition of a 3-D anchored-box union."""
    n = len(corners)
    if not n:
        return
    x, y, z = zip(*corners)

    order = sorted(range(n), key=lambda i: (-y[i], -x[i]))
    pos = [0] * n
    for k, i in enumerate(order):
        pos[i] = k

    levels: dict[float, list[int]] = {}
    for i, zz in enumerate(z):
        levels.setdefault(zz, []).append(i)

    bit = [0] * (n + 1)  # Fenwick rank/select array
    active = [False] * n
    top = [0.0] * n
    size = 0

    def add(k: int, delta: int) -> None:
        k += 1
        while k <= n:
            bit[k] += delta
            k += k & -k

    def rank(k: int) -> int:
        total = 0
        while k:
            total += bit[k]
            k -= k & -k
        return total

    def select(r: int) -> int:
        k = 0
        step = 1 << (n.bit_length() - 1)
        while step:
            j = k + step
            if j <= n and bit[j] < r:
                k, r = j, r - bit[j]
            step >>= 1
        return k

    def predecessor(k: int) -> int:
        r = rank(k)
        return select(r) if r else -1

    def successor(k: int) -> int:
        r = rank(k + 1)
        return select(r + 1) if r < size else -1

    def strip(k: int, x_lo: float, z_lo: float) -> Box3 | None:
        lo = (x_lo, 0.0, z_lo)
        hi = (x[order[k]], y[order[k]], top[k])
        return (lo, hi) if all(lo[j] < hi[j] for j in range(3)) else None

    for zz in sorted(levels, reverse=True):
        for i in sorted(levels[zz], key=pos.__getitem__):
            k = pos[i]
            left, right = predecessor(k), successor(k)
            if left != -1 and x[order[left]] >= x[i]:
                continue

            removed = []
            while right != -1 and x[order[right]] <= x[i]:
                removed.append(right)
                right = successor(right)

            x_lo = x[order[left]] if left != -1 else 0.0
            for r in removed:
                box = strip(r, x_lo, zz)
                if box:
                    yield box
                x_lo = x[order[r]]

            if right != -1:
                box = strip(right, x_lo, zz)
                if box:
                    yield box
                top[right] = zz

            for r in removed:
                add(r, -1)
                active[r] = False
            add(k, 1)
            active[k], top[k] = True, zz
            size += 1 - len(removed)

    x_lo = 0.0
    for k in range(n):
        if active[k]:
            box = strip(k, x_lo, 0.0)
            if box:
                yield box
            x_lo = x[order[k]]


def sweep_sections_4d(corners: list[Point4]) -> Iterator[Sweep4]:
    """Yield q4 slabs, their 3-D union boxes, HV3, and finite HV3 change."""
    levels: dict[float, list[Point3]] = {}
    for q1, q2, q3, q4 in corners:
        levels.setdefault(q4, []).append((q1, q2, q3))

    q4_levels = sorted(levels, reverse=True)
    active: list[Point3] = []
    previous_hv3 = 0.0

    for k, q4_hi in enumerate(q4_levels):
        active.extend(levels[q4_hi])
        q4_lo = q4_levels[k + 1] if k + 1 < len(q4_levels) else 0.0
        section = list(emit_boxes_3d(active))
        hv3 = fsum(prod(hi[j] - lo[j] for j in range(3)) for lo, hi in section)
        change = hv3 - previous_hv3 if isfinite(hv3) and isfinite(previous_hv3) else None
        yield q4_lo, q4_hi, section, hv3, change
        previous_hv3 = hv3


def emit_boxes_4d(corners: list[Point4]) -> Iterator[Box4]:
    """Emit a disjoint 4-D decomposition by an outer q4 sweep."""
    for q4_lo, q4_hi, section, _, _ in sweep_sections_4d(corners):
        if q4_lo < q4_hi:
            for lo, hi in section:
                yield lo + (q4_lo,), hi + (q4_hi,)


def integral_r2_4d(points: Iterable[Iterable[float]]) -> float:
    """Return the unnormalised continuous integral R2 value in four objectives."""
    p = [tuple(map(float, point)) for point in points]
    if not p or any(len(point) != 4 for point in p):
        raise ValueError("expected a nonempty set of four-dimensional points")
    if any(any(not isfinite(x) or x < 0.0 for x in point) for point in p):
        raise ValueError("loss coordinates must be finite and nonnegative")

    anchor = tuple(max(point[j] for point in p) for j in range(4))

    def reciprocal(point: tuple[float, ...]) -> Point4:
        return tuple(inf if x == 0.0 else 1.0 / x for x in point)  # type: ignore[return-value]

    corners = [reciprocal(point) for point in p]
    u = reciprocal(anchor)
    orthant: Box4 = ((0.0,) * 4, (inf,) * 4)

    base = fsum(mu4(box) for box in outside(orthant, u))
    gain = fsum(
        mu4(piece)
        for box in emit_boxes_4d(corners)
        for piece in outside(box, u)
    )
    return fsum((base, -gain))


def simplex_front_4d(n: int, seed: int) -> list[Point4]:
    """Generate a deterministic positive nondominated front on the simplex."""
    from random import Random

    rng = Random(seed)
    front: list[Point4] = []
    for _ in range(n):
        raw = [rng.expovariate(1.0) for _ in range(4)]
        total = sum(raw)
        front.append(tuple(x / total for x in raw))  # type: ignore[arg-type]
    return front


if __name__ == "__main__":
    front = [(1, 2, 3, 4), (2, 1, 2, 3), (3, 3, 1, 2), (4, 2, 2, 1)]
    print(f"R2(P) = {integral_r2_4d(front):.12g}")
