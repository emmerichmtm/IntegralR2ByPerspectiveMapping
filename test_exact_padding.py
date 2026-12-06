"""Independent exact checks of reciprocal integration and zero padding."""
from contextlib import redirect_stdout
from fractions import Fraction
from io import StringIO
from math import factorial
import unittest
from unittest.mock import patch

from sanity_checks import (check_fixed_dimensional_padding,
                           exact_r2_reciprocal_grid, r2_reciprocal_diagonal)


class ExactPaddingTests(unittest.TestCase):
    def test_symmetric_singletons(self):
        # The simplex average of max(w_i) is H_N/N.
        for dimension in range(2, 7):
            harmonic = sum((Fraction(1, k) for k in range(1, dimension + 1)), Fraction(0))
            with self.subTest(dimension=dimension):
                self.assertEqual(exact_r2_reciprocal_grid([(1,) * dimension]),
                                 harmonic / factorial(dimension))

    def test_normalization_on_padded_singleton(self):
        expected = {2: Fraction(3, 4), 3: Fraction(1, 4),
                    4: Fraction(1, 16), 5: Fraction(1, 80), 6: Fraction(1, 480)}
        for dimension, value in expected.items():
            with self.subTest(dimension=dimension):
                self.assertEqual(exact_r2_reciprocal_grid([(1, 1) + (0,) * (dimension - 2)]), value)

    def test_multiple_point_sets(self):
        cases = [[Fraction(1, 4), Fraction(2, 5), Fraction(4, 5)],
                 [Fraction(k, 6) for k in range(1, 6)],
                 [Fraction(1, 3), Fraction(2, 3), Fraction(1, 3)]]
        for params in cases:
            reference = r2_reciprocal_diagonal(params)
            for dimension in range(2, 7):
                points = [(1 / s, 1 / (1 - s)) + (0,) * (dimension - 2) for s in params]
                with self.subTest(params=params, dimension=dimension):
                    self.assertEqual(factorial(dimension - 1) * exact_r2_reciprocal_grid(points),
                                     Fraction(2, dimension) * reference)

    def test_zero_and_dominated_points(self):
        self.assertEqual(exact_r2_reciprocal_grid([(0, 0, 0), (1, 1, 1)]), 0)
        self.assertEqual(exact_r2_reciprocal_grid([(1, 1, 0), (2, 2, 0), (1, 1, 0)]),
                         Fraction(1, 4))

    def test_check_rejects_an_incorrect_independent_value(self):
        with patch("sanity_checks.exact_r2_reciprocal_grid", return_value=Fraction(0)):
            with redirect_stdout(StringIO()), self.assertRaises(AssertionError):
                check_fixed_dimensional_padding()


if __name__ == "__main__":
    unittest.main()
