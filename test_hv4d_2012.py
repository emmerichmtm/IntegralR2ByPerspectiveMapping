"""Independent checks of the CCCG 2012 signed-box adaptation."""

from itertools import combinations, product
from math import fsum, prod
import unittest

import numpy as np

from integral_r2_hv4d_2012 import hypervolume_4d, integral_r2_4d, signed_boxes_minimization_4d
from integral_r2_tree_free_4d import integral_r2_4d as nested_r2


def inclusion_exclusion(points, reference):
    return fsum((-1)**(n+1)*prod(max(0, reference[j]-max(p[j] for p in group)) for j in range(4))
                for n in range(1,len(points)+1) for group in combinations(points,n))


class Hv4d2012Tests(unittest.TestCase):
    def test_exact_volume_with_ties_dominance_and_boundary(self):
        points = [(1,3,2,1),(3,1,1,2),(2,2,3,0),(1,3,2,1),(4,4,4,4),(5,0,0,0)]
        ref = (5,5,5,5)
        self.assertEqual(hypervolume_4d(points,ref),inclusion_exclusion(points,ref))
        self.assertEqual(hypervolume_4d(points[::-1],ref),inclusion_exclusion(points,ref))
        self.assertEqual(hypervolume_4d([],ref),0)
        with self.assertRaises(ValueError):
            hypervolume_4d([(6,1,1,1)],ref)

    def test_signed_box_indicator_on_all_grid_cells(self):
        # These projections force both additions and removals during the sweep.
        points = [(1,3,2,1),(3,1,1,2),(2,2,3,0),(1,1,1,3)]
        ref = (4,4,4,4)
        boxes = list(signed_boxes_minimization_4d(points,ref))
        self.assertTrue(any(sign==-1 for sign,_ in boxes))
        for x in product((.5,1.5,2.5,3.5),repeat=4):
            expected=int(any(all(p[j]<=x[j] for j in range(4)) for p in points))
            actual=sum(sign for sign,(lo,hi) in boxes if all(lo[j]<x[j]<hi[j] for j in range(4)))
            self.assertEqual(actual,expected,x)

    def test_random_integer_sets_against_inclusion_exclusion(self):
        rng=np.random.default_rng(20261205)
        for _ in range(100):
            points=rng.integers(0,7,(7,4)).tolist()
            self.assertEqual(hypervolume_4d(points,(7,)*4),inclusion_exclusion(points,(7,)*4))

    def test_r2_against_nested_evaluator_and_homogeneity(self):
        rng=np.random.default_rng(17)
        for gamma in (.5,1.,2.):
            p=np.abs(rng.normal(size=(12,4)))
            p/=np.linalg.norm(p,axis=1,keepdims=True)
            p=p**(2/gamma)
            expected=nested_r2(p)
            self.assertAlmostEqual(integral_r2_4d(p),expected,places=12)
            self.assertAlmostEqual(integral_r2_4d(p[:,[2,0,3,1]]),expected,places=12)
            self.assertAlmostEqual(integral_r2_4d(3*p),3*expected,places=12)
        self.assertAlmostEqual(integral_r2_4d([(1,)*4]),25/288,places=13)
        with self.assertRaises(ValueError):
            integral_r2_4d([(0,1,1,1)])


if __name__ == '__main__':
    unittest.main()
