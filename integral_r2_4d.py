"""Expose the recovered four-dimensional evaluator under the article's filename."""
from integral_r2_tree_free_4d import (
    Box3, Box4, Point3, Point4, Sweep4, emit_boxes_3d, emit_boxes_4d,
    integral_r2_4d, mu4, outside, simplex_front_4d, sweep_sections_4d,
)

if __name__ == "__main__":
    front = [(1, 2, 3, 4), (2, 1, 2, 3), (3, 3, 1, 2), (4, 2, 2, 1)]
    print(f"R2(P) = {integral_r2_4d(front):.12g}")
