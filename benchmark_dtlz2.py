"""Run the recovered DTLZ2 driver without overwriting the archived reference CSVs."""
from benchmark_integral_r2_dtlz2 import (
    SEED, SIZES, dtlz2_cpu_rows, median_process_cpu_seconds,
    sample_dtlz2_front, verification_2d,
)
from reproduce_comparison_tables import main

if __name__ == "__main__":
    main(default_suite="dtlz2")
