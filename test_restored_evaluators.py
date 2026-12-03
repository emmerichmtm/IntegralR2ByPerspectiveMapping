"""Check the recovered evaluators against analytic identities and known geometry."""
from fractions import Fraction
from itertools import combinations
from math import prod
import unittest

from integral_r2_2d import integral_r2_2d_neighbors
from integral_r2_3d import integral_r2_3d
from integral_r2_4d import integral_r2_4d
from benchmark_integral_r2_3d_subdivision import original_3d_example


class RestoredEvaluatorTests(unittest.TestCase):
    def test_symmetric_singleton(self):
        self.assertAlmostEqual(integral_r2_3d([(1, 1, 1)]), float(Fraction(11, 36)), places=13)
        self.assertAlmostEqual(integral_r2_4d([(1, 1, 1, 1)]), float(Fraction(25, 288)), places=13)

    def test_zero_padding_with_ties_and_dominated_points(self):
        fronts = [[(2, 1)], [(5, 5), (4, 6), (2, 7), (7, 4)],
                  [(0, 1), (1, 0), (0, 1), (2, 2)], [(0, 0), (1, 1)]]
        for points in fronts:
            with self.subTest(points=points):
                reference = integral_r2_2d_neighbors(points)
                self.assertAlmostEqual(integral_r2_3d([tuple(p) + (0,) for p in points]), reference / 3, places=12)
                self.assertAlmostEqual(integral_r2_4d([tuple(p) + (0, 0) for p in points]), reference / 12, places=12)

    def test_published_decomposition_is_disjoint(self):
        boxes, volume = original_3d_example()
        self.assertEqual(len(boxes), 11)
        self.assertEqual(volume, 128)
        for (lo1, hi1), (lo2, hi2) in combinations(boxes, 2):
            overlap = prod(max(0, min(hi1[j], hi2[j]) - max(lo1[j], lo2[j])) for j in range(3))
            self.assertEqual(overlap, 0)


if __name__ == "__main__":
    unittest.main()
