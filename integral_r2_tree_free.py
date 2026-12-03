"""Tree-free 3-D integral R2 evaluator (binary64 implementation).

The functions ``emit_boxes_3d`` and ``integral_r2_3d`` align with the two
pseudocode algorithms in the accompanying manuscript.
"""

from math import fsum, inf

Box = tuple[tuple[float, float, float], tuple[float, float, float]]
Point = tuple[float, float, float]


def mu3(box: Box) -> float:
    """Weighted measure of one (possibly semi-infinite) box."""
    lo, hi = box
    terms = []
    for mask in range(8):
        s = sum(hi[j] if mask >> j & 1 else lo[j] for j in range(3))
        if s == 0.0:
            raise ValueError("box touches the singular origin")
        if s < inf:  # terms containing +inf are exactly zero
            terms.append((-1.0 if mask.bit_count() & 1 else 1.0) / s)
    return fsum(terms) / 6.0


def outside(box: Box, u: Point):
    """Emit the at most three boxes in ``box \\ [0,u]``."""
    lo, hi = box
    lx, ly, lz = lo
    hx, hy, hz = hi
    pieces = (
        ((max(lx, u[0]), ly, lz), (hx, hy, hz)),
        ((lx, max(ly, u[1]), lz), (min(hx, u[0]), hy, hz)),
        ((lx, ly, max(lz, u[2])), (min(hx, u[0]), min(hy, u[1]), hz)),
    )
    for a, b in pieces:
        if all(a[j] < b[j] for j in range(3)):
            yield a, b


def emit_boxes_3d(corners: list[Point]):
    """Emit a disjoint decomposition of the reciprocal anchored-box union."""
    n = len(corners)
    x, y, z = zip(*corners)

    # Static order pi: decreasing q_2, ties by decreasing q_1.
    order = sorted(range(n), key=lambda i: (-y[i], -x[i]))
    pos = [0] * n
    for k, i in enumerate(order):
        pos[i] = k

    levels: dict[float, list[int]] = {}
    for i, zz in enumerate(z):
        levels.setdefault(zz, []).append(i)

    # Prefix-count array for rank/select on active static-order positions.
    bit = [0] * (n + 1)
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

    def strip(k: int, x_lo: float, z_lo: float):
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


def integral_r2_3d(points) -> float:
    """Return the unnormalised continuous integral R2 value in three objectives."""
    p = [tuple(map(float, point)) for point in points]
    if not p or any(len(point) != 3 or min(point) < 0.0 for point in p):
        raise ValueError("expected a nonempty set of nonnegative triples")

    anchor = tuple(max(point[j] for point in p) for j in range(3))

    def reciprocal(point):
        return tuple(inf if value == 0.0 else 1.0 / value for value in point)

    corners = [reciprocal(point) for point in p]
    u = reciprocal(anchor)
    orthant = ((0.0, 0.0, 0.0), (inf, inf, inf))

    base = fsum(mu3(box) for box in outside(orthant, u))
    gain = fsum(
        mu3(piece)
        for box in emit_boxes_3d(corners)
        for piece in outside(box, u)
    )
    return fsum((base, -gain))


if __name__ == "__main__":
    front = [(1, 2, 3), (2, 1, 2), (3, 3, 1)]
    print(f"R2(P) = {integral_r2_3d(front):.12g}")
