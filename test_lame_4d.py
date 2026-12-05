"""Check four-dimensional supersphere sampling and the independent HV grid."""
from itertools import combinations
from math import fsum, prod
import unittest
import numpy as np

from benchmark_integral_r2_dtlz2 import sample_dtlz2_front
from benchmark_lame_4d_scaling import front_from_sphere_4d, hypervolume_4d_grid
from integral_r2_hv4d_2012 import hypervolume_4d


class Lame4dTests(unittest.TestCase):
    def test_front_equation_and_axis_intercepts(self):
        sphere=sample_dtlz2_front(800,4,20260721)
        for gamma in (.5,1.,2.):
            p=front_from_sphere_4d(sphere,gamma)
            np.testing.assert_allclose(np.sum(p**gamma,axis=1),1,atol=3e-14,rtol=0)
            np.testing.assert_array_equal(front_from_sphere_4d(np.eye(4),gamma),np.eye(4))
        with self.assertRaises(ValueError):
            front_from_sphere_4d(np.ones((2,3)),1)

    def test_grid_check_against_exact_inclusion_exclusion(self):
        rng=np.random.default_rng(42)
        for _ in range(25):
            p=rng.integers(0,7,(6,4)).tolist()
            exact=fsum((-1)**(n+1)*prod(7-max(q[j] for q in group) for j in range(4))
                       for n in range(1,len(p)+1) for group in combinations(p,n))
            self.assertEqual(hypervolume_4d_grid(p,(7,)*4),exact)
            self.assertEqual(hypervolume_4d(p,(7,)*4),exact)
        self.assertEqual(hypervolume_4d_grid([], (7,)*4),0)


if __name__ == '__main__':
    unittest.main()
