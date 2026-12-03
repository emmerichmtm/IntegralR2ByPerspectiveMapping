"""Regression checks for CPU clocks that return zero on short intervals."""
import unittest
from unittest.mock import patch

from integral_r2_perspective import benchmark_process_cpu


class QuantizedClock:
    def __init__(self):
        self.work_ns = 0
        self.calls = 0

    def read(self):
        return (self.work_ns // 16_000_000) * 16_000_000

    def work(self):
        self.calls += 1
        self.work_ns += 3_000_000


class CpuTimingTests(unittest.TestCase):
    def test_coarse_clock_is_resolved_by_batching(self):
        clock = QuantizedClock()
        with patch('integral_r2_perspective.time.process_time_ns', clock.read):
            result = benchmark_process_cpu(clock.work, min_batch_seconds=0.04, repeats=7)
        self.assertEqual(result.calls_per_batch, 16)
        self.assertEqual(result.batch_cpu_nanoseconds, (48_000_000,) * 7)
        self.assertEqual(result.median_seconds_per_call, 0.003)
        self.assertGreater(clock.calls, 16 * 7)  # Warm-up/calibration excluded.

    def test_stalled_clock_raises_instead_of_inventing_a_duration(self):
        with patch('integral_r2_perspective.time.process_time_ns', return_value=0):
            with self.assertRaises(RuntimeError):
                benchmark_process_cpu(lambda: None, max_batch_calls=8)

    def test_invalid_configuration_is_rejected(self):
        for kwargs in [{'repeats': 0}, {'repeats': 1.5}, {'min_batch_seconds': 0},
                       {'min_batch_seconds': float('nan')}, {'max_batch_calls': 0}]:
            with self.subTest(kwargs=kwargs), self.assertRaises(ValueError):
                benchmark_process_cpu(lambda: None, **kwargs)


if __name__ == '__main__':
    unittest.main()
