"""Independent volume checks for the matched HV and R2 timing experiment."""

import itertools
import math
import unittest

import numpy as np

from benchmark_integral_r2_dtlz2 import sample_dtlz2_front
from benchmark_lame_3d import FRONTS, front_from_sphere
from benchmark_lame_hv_r2 import HV_REFERENCE, hypervolume_3d, hypervolume_3d_slicing


class HypervolumeTests(unittest.TestCase):
    def test_exact_singleton_and_two_box_union(self):
        ref = (5, 6, 7)
        self.assertEqual(hypervolume_3d([(1, 2, 3)], ref), 64)
        points = [(1, 4, 2), (3, 1, 3)]
        volumes = [math.prod(ref[j]-p[j] for j in range(3)) for p in points]
        overlap = math.prod(ref[j]-max(p[j] for p in points) for j in range(3))
        self.assertEqual(hypervolume_3d(points, ref), sum(volumes)-overlap)

    def test_ties_dominated_points_and_reference_boundary(self):
        points = [(1, 2, 3), (2, 1, 3), (1, 2, 3), (3, 3, 4), (5, 0, 0)]
        ref = (5, 6, 7)
        exact = 0
        for n in range(1, len(points)+1):
            for subset in itertools.combinations(points, n):
                exact += (-1)**(n+1)*math.prod(ref[j]-max(p[j] for p in subset) for j in range(3))
        self.assertEqual(hypervolume_3d(points, ref), exact)
        self.assertEqual(hypervolume_3d(points[::-1], ref), exact)
        self.assertEqual(hypervolume_3d([(5, 0, 0)], ref), 0)
        self.assertEqual(hypervolume_3d([], ref), 0)
        with self.assertRaises(ValueError):
            hypervolume_3d([(6, 1, 1)], ref)

    def test_all_three_100_point_fronts_against_independent_slicing(self):
        sphere = sample_dtlz2_front(100, 3, 20260720)
        for gamma, shape in FRONTS:
            with self.subTest(front=shape):
                points = front_from_sphere(sphere, gamma)
                value = hypervolume_3d(points)
                self.assertAlmostEqual(value, hypervolume_3d_slicing(points), places=13)
                shifted = points + np.array([3, -2, 1])
                ref = np.array(HV_REFERENCE) + np.array([3, -2, 1])
                self.assertAlmostEqual(value, hypervolume_3d(shifted, ref), places=13)


if __name__ == "__main__":
    unittest.main()
