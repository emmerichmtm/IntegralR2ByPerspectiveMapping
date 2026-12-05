"""Signed-box adaptation of the O(n^2) HV4D sweep from CCCG 2012.

A. P. Guerreiro, C. M. Fonseca, and M. T. M. Emmerich,
A Fast Dimension-Sweep Algorithm for the Hypervolume Indicator in Four
Dimensions, Algorithms 1--4, https://2012.cccg.ca/papers/paper70.pdf.

This is a new Python implementation of the published algorithms. It emits the
boxes of each signed 3-D contribution update, extended from the update's fourth
coordinate to the reference boundary. The resulting signed box indicator sum
equals the 4-D union indicator almost everywhere. It is not a disjoint positive
box decomposition. Linearity permits ordinary or perspective-weighted measures.

There are at most 2n contribution calls. Each scans sorted active lists and
creates/closes O(n) boxes. Lists are maintained by O(n) insertion/removal, and
the temporary box list is a deque. Total time is O(n^2) and auxiliary space is
O(n), excluding collected output. This finite-coordinate implementation rejects
zero R2 losses rather than approximating their infinite reciprocal endpoints.
"""

from bisect import insort
from collections import deque
from itertools import chain
from math import fsum, inf, isfinite, prod

from integral_r2_tree_free_4d import mu4, outside


def contribution_boxes_3d(point, by_y, by_z, reference):
    """Yield the exclusive boxes of point against a 3-D nondominated set.

The set must contain no point weakly dominated by point. The caller maintains
this precondition by removing dominated projections before an insertion.
Input lists are already sorted by y and z. Work and output are linear in their
length. Every live rectangle has lower y=point.y and lower z=point.z.
"""
    px, py, pz = point
    rx, ry, rz = reference
    earlier = [q for q in by_y if q[2] <= pz]
    right = min((q[0] for q in earlier if q[1] <= py), default=rx)
    if right <= px:
        return
    boxes = deque()
    # Algorithm 3, with the upper-y sentinel closing the leftmost rectangle.
    for qx, qy, _ in chain((q for q in earlier if q[1] > py), [(-inf, ry, -inf)]):
        if qx >= right:
            continue
        left = max(px, qx)
        if left < right and py < qy:
            boxes.appendleft((left, right, qy))
        right = qx
        if qx <= px:
            break
    # Algorithm 4. Each rectangle is removed once and creates at most one
    # replacement, so these deque operations amortize to linear total work.
    for qx, qy, qz in chain((q for q in by_z if q[2] > pz), [(-inf, -inf, rz)]):
        if not boxes:
            break
        if qx <= px:
            if qy <= py:
                while boxes:
                    left, right, top = boxes.popleft()
                    if pz < qz:
                        yield (left, py, pz), (right, top, qz)
            else:
                last_right = None
                while boxes and boxes[0][2] > qy:
                    left, right, top = boxes.popleft()
                    if pz < qz:
                        yield (left, qy, pz), (right, top, qz)
                    last_right = right
                if last_right is not None:
                    boxes.appendleft((px, last_right, qy))
        else:
            # Nondominance and prior removals guarantee qy <= py here.
            assert qy <= py
            while boxes and boxes[-1][1] > qx:
                left, right, top = boxes.pop()
                if pz < qz:
                    yield (max(left, qx), py, pz), (right, top, qz)
                if left < qx:
                    boxes.append((left, qx, top))
                    break


def _validated_points(points, reference):
    reference = tuple(map(float, reference))
    if len(reference) != 4 or not all(isfinite(x) for x in reference):
        raise ValueError("expected a finite four-dimensional reference point")
    converted = [tuple(map(float, p)) for p in points]
    if any(len(p) != 4 or not all(isfinite(x) for x in p) for p in converted):
        raise ValueError("expected finite four-dimensional points")
    if any(any(p[j] > reference[j] for j in range(4)) for p in converted):
        raise ValueError("the reference point must be weakly worse than every point")
    return converted, reference


def signed_boxes_minimization_4d(points, reference=(1., 1., 1., 1.)):
    """Yield (sign, (lo, hi)) whose indicator sum is union [p,reference]."""
    points, reference = _validated_points(points, reference)
    # Zero-volume reference-boundary points can be discarded. The outer sweep
    # also discards points dominated by previously processed projections.
    ordered = sorted((p for p in points if all(p[j] < reference[j] for j in range(4))),
                     key=lambda p: (p[3], p[2], p[1], p[0]))
    by_y, by_z = [], []
    for point in ordered:
        p, w = point[:3], point[3]
        if any(all(q[j] <= p[j] for j in range(3)) for q in by_y):
            continue
        removed = [q for q in by_y if all(p[j] <= q[j] for j in range(3))]
        for q in removed:
            by_y.remove(q)
            by_z.remove(q)
            for lo, hi in contribution_boxes_3d(q, by_y, by_z, reference[:3]):
                yield -1, (lo+(w,), hi+(reference[3],))
        for lo, hi in contribution_boxes_3d(p, by_y, by_z, reference[:3]):
            yield 1, (lo+(w,), hi+(reference[3],))
        insort(by_y, p, key=lambda q: (q[1], q[0], q[2]))
        insort(by_z, p, key=lambda q: (q[2], q[0], q[1]))


def signed_anchored_boxes_4d(corners):
    """Reflect finite anchored boxes [0,b] into minimization coordinates."""
    points = [tuple(-float(x) for x in b) for b in corners]
    for sign, (lo, hi) in signed_boxes_minimization_4d(points, (0.,)*4):
        yield sign, (tuple(-x for x in hi), tuple(-x for x in lo))


def hypervolume_4d(points, reference=(1., 1., 1., 1.)):
    """Return minimization hypervolume using the signed CCCG 2012 box sweep."""
    return fsum(sign*prod(hi[j]-lo[j] for j in range(4))
                for sign, (lo, hi) in signed_boxes_minimization_4d(points, reference))


def integral_r2_4d(points):
    """Return integral R2 on the coordinate simplex, whose mass is 1/6.

Losses are relative to ideal point zero and must be finite and strictly
positive. The existing nested evaluator remains available for zero losses.
"""
    p = [tuple(map(float, point)) for point in points]
    if not p or any(len(point) != 4 or any(not isfinite(x) or x <= 0 for x in point) for point in p):
        raise ValueError("expected nonempty finite strictly positive four-dimensional losses")
    anchor = tuple(max(point[j] for point in p) for j in range(4))
    corners = [tuple(1./x for x in point) for point in p]
    if any(not isfinite(x) for b in corners for x in b):
        raise ValueError("loss reciprocals must be finite")
    u = tuple(1./x for x in anchor)
    orthant = ((0.,)*4, (inf,)*4)
    base = fsum(mu4(box) for box in outside(orthant, u))
    gain = fsum(sign*mu4(piece)
                for sign, box in signed_anchored_boxes_4d(corners)
                for piece in outside(box, u))
    return fsum((base, -gain))
