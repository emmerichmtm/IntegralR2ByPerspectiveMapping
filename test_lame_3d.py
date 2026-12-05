"""Independent checks of the Lame construction, envelope, and finite-set values."""

import math
import unittest

import numpy as np
from scipy.integrate import quad

from benchmark_lame_3d import FRONTS, continuous_envelope, front_from_sphere
from benchmark_integral_r2_dtlz2 import sample_dtlz2_front
from integral_r2_tree_free import integral_r2_3d
from r2_subdivision3d import exact_r2_3d


class LameFrontTests(unittest.TestCase):
    def test_axes_and_front_equation(self):
        sphere = sample_dtlz2_front(50, 3, 20260720)
        for gamma, _ in FRONTS:
            np.testing.assert_array_equal(front_from_sphere(np.eye(3), gamma), np.eye(3))
            points = front_from_sphere(sphere, gamma)
            np.testing.assert_allclose(np.sum(points**gamma, axis=1), 1, atol=1e-14, rtol=0)
            if gamma == 2:
                np.testing.assert_array_equal(points, sphere)

    def test_envelope_symmetry_boundary_and_attainment(self):
        weights = np.array([0.2, 0.3, 0.5])
        sphere = sample_dtlz2_front(50, 3, 91)
        for gamma, _ in FRONTS:
            self.assertAlmostEqual(continuous_envelope((1/3,)*3, gamma), 3**(-1-1/gamma), places=14)
            self.assertEqual(continuous_envelope((0, 0.4, 0.6), gamma), 0)
            self.assertEqual(continuous_envelope((1, 0, 0), gamma), 0)
            value = continuous_envelope(weights, gamma)
            minimizer = value/weights
            self.assertAlmostEqual(float(np.sum(minimizer**gamma)), 1, places=14)
            self.assertTrue(np.all(np.max(front_from_sphere(sphere, gamma)*weights, axis=1) >= value-1e-14))
            self.assertAlmostEqual(continuous_envelope(weights[::-1], gamma), value, places=14)
            self.assertAlmostEqual(continuous_envelope(weights*7, gamma), 7*value, places=14)

    def test_exact_two_dimensional_linear_reference(self):
        value, error = quad(lambda w: continuous_envelope((w, 1-w), 1), 0, 1)
        self.assertAlmostEqual(value, 1/6, places=14)
        self.assertLess(error, 1e-12)

    def test_three_shapes_against_independent_arrangements(self):
        sphere = sample_dtlz2_front(3, 3, 20260720)
        for gamma, _ in FRONTS:
            with self.subTest(gamma=gamma):
                points = front_from_sphere(sphere, gamma)
                self.assertAlmostEqual(integral_r2_3d(points), exact_r2_3d(points).value, places=11)


if __name__ == "__main__":
    unittest.main()
