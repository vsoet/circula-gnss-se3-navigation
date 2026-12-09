import math
import unittest

from cgnss.odometry import WheelYawTape, advance

N = 10**9


class OdometryTests(unittest.TestCase):
    def test_exact_turn(self):
        x, y, yaw = advance(0, 0, 0, 2, 1, math.pi/2)
        self.assertAlmostEqual(x, 2)
        self.assertAlmostEqual(y, 2)
        self.assertAlmostEqual(yaw, math.pi/2)

    def test_straight_line_and_zero_duration(self):
        self.assertEqual(advance(3, 4, 0, 2, 0, 3), (9, 4, 0))
        self.assertEqual(advance(3, 4, 1, 2, 9, 0), (3, 4, 1))

    def test_future_sample_does_not_change_prefix(self):
        a = WheelYawTape([(0, 0, 3), (N, 9, 30)])
        b = WheelYawTape([(0, 0, 3), (2*N, 30, 1)])
        args = (0, N, (0, 0, 0))
        options = dict(sign=1, bias=0, max_age_ns=N)
        self.assertEqual(a.propagate(*args, **options), (3, 0, 0))
        self.assertEqual(a.propagate(*args, **options), b.propagate(*args, **options))

    def test_missing_and_stale_coverage(self):
        a = WheelYawTape([(N, 0, 3), (3*N, 1, 1)])
        opt = dict(sign=1, bias=0, max_age_ns=N)
        self.assertIsNone(a.propagate(0, N, (0, 0, 0), **opt))
        self.assertIsNone(a.propagate(N, 2*N+1, (0, 0, 0), **opt))
        self.assertEqual(a.propagate(3*N, 3*N, (2, 3, 4), **opt), (2, 3, 4))

    def test_invalid_input_is_not_silently_repaired(self):
        with self.assertRaises(ValueError):
            WheelYawTape([(0, 0, 1), (0, 0, 2)])
        with self.assertRaises(ValueError):
            advance(0, 0, 0, -1, 0, 1)
