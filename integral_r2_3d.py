"""Expose the recovered three-dimensional evaluator under the article's filename."""
from integral_r2_tree_free import Box, Point, emit_boxes_3d, integral_r2_3d, mu3, outside

if __name__ == "__main__":
    front = [(1, 2, 3), (2, 1, 2), (3, 3, 1)]
    print(f"R2(P) = {integral_r2_3d(front):.12g}")
