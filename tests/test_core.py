import math
import unittest
from cgnss.core import (causal_index, circular_mutual_information,
                        double_difference_covariance, log_circula, wrap)


class CoreTest(unittest.TestCase):
    def test_branch_cut(self):
        self.assertEqual(wrap(math.pi), -math.pi)
        self.assertAlmostEqual(log_circula(.2, 1, .9),
                               log_circula(.2 + math.tau, 1, .9))

    def test_uniform_margins(self):
        for r in (0.0, .4, .9):
            for u in (0., 2., 4.):
                v = [math.exp(log_circula(u, math.tau*i/1024, r, .7))
                     for i in range(1024)]
                self.assertAlmostEqual(math.fsum(v)/len(v), 1., places=12)

    def test_mi(self):
        for r in (0., .5, .9):
            z = [log_circula(0., math.tau*i/1024, r) for i in range(1024)]
            self.assertAlmostEqual(math.fsum(math.exp(x)*x for x in z)/len(z),
                                   circular_mutual_information(r), places=12)

    def test_common_reference_covariance(self):
        self.assertEqual(double_difference_covariance([1., 2., 3.], 1),
                         ((3., 2.), (2., 5.)))

    def test_causal_availability_and_staleness(self):
        self.assertIsNone(causal_index([100, 150], 99, 100))
        self.assertEqual(causal_index([100, 150], 149, 50), 0)
        self.assertEqual(causal_index([100, 150], 150, 0), 1)
        self.assertIsNone(causal_index([100, 150], 149, 48))
        with self.assertRaises(ValueError):
            causal_index([100, 100], 149, 50)

    def test_invalid_parameters(self):
        for r in (-1., 1., math.nan):
            with self.assertRaises(ValueError):
                log_circula(0., 0., r)
        with self.assertRaises(ValueError):
            double_difference_covariance([1., 0.], 0)
