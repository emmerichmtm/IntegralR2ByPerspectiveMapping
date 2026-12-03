# Tchebycheff Shadow Perspective Mapping for Integral R2

This directory contains a compiled standalone report and Python verification code for computing the integral R2 indicator by the Tchebycheff shadow perspective mapping.

## Files

- `integral_r2_tchebycheff_perspective_report.pdf` is the compiled report.
- `integral_r2_perspective.py` contains the perspective-map implementation for 3-D absolute integral R2 and anchor-normalized improvement.
- `r2_subdivision3d.py` contains the subdivision-based exact evaluator used for verification.
- `sanity_checks.py` contains sanity checks related to complexity proofs.
- `verification_results.csv` records the reference perspective, subdivision, and Monte Carlo values with measured CPU times.
- `verification_results.metadata.json` records the environment, source hashes, random seeds, and raw CPU batches for that run.
- `requirements-verification.txt` pins the dependencies, and `.python-version` records the tested Python version.
- `test_perspective_timing.py` checks the timing procedure with a coarse or stalled CPU clock.
- `check_verification_results.py` compares a rerun with the reference and checks the raw timing evidence.

## Mathematical setting

The ideal point is translated to the origin. Every approximation point is assumed to be a strictly positive loss vector. Equivalently, in the original objective space, the ideal point strictly dominates every approximation point.

The main functions are:

- `perspective_r2_value(points, anchor=None)` computes the absolute unnormalised integral R2 value.
- `perspective_r2_improvement(points, anchor)` computes `R2({anchor}) - R2(points)`.
- `single_point_r2_perspective(point)` computes `R2({point})` by semi-infinite weighted boxes.

The code uses a transparent z-sweep box emitter for reproducibility. The report separates the box emitter from the weighted integration step. Replacing this emitter by an O(n log n), O(n)-box tree-free 3-D hypervolume emitter gives the O(n log n) consequence described in the paper.

## Reproduce the verification

The reference run used CPython 3.12.2, NumPy 2.3.5, Shapely 2.1.2, and GEOS 3.13.1 on Windows 11 with an AMD Ryzen 7 5800H processor. Install Python 3.12.2 and create a fresh environment. On Windows PowerShell, run the following commands from the repository root.

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe --version
.\.venv\Scripts\python.exe -m pip install -r requirements-verification.txt
.\.venv\Scripts\python.exe -m unittest -v test_perspective_timing
.\.venv\Scripts\python.exe integral_r2_perspective.py --output reproduced.csv
.\.venv\Scripts\python.exe check_verification_results.py --actual reproduced.csv
```

On Linux or macOS, use `python3.12 -m venv .venv` and replace `.\.venv\Scripts\python.exe` with `.venv/bin/python`. Confirm that the reported version is 3.12.2 when reproducing the recorded environment. If pip 24 reports a certificate error on Windows, `python -m pip --use-feature=truststore install -r requirements-verification.txt` uses the system trust store. Run that command with the environment's Python executable.

The rerun writes `reproduced.csv` and `reproduced.metadata.json`, leaving the reference files intact. The checker compares numerical columns with relative tolerance `1e-10` and absolute tolerance `1e-12`. It also verifies positive CPU statistics against the raw batches. Runtime values and calibrated batch sizes can vary across machines and runs. Monte Carlo calculations use 100,000 samples with seeds 42 and 43.

To replace the reference files after a deliberate new reference run, use `python integral_r2_perspective.py` with the environment's Python executable. This regenerates `verification_results.csv`. The CSV reports both absolute R2 values and anchor-normalized improvement values, compared against a subdivision-based exact evaluator and Monte Carlo estimates.

## CPU timing correction

Short individual calls returned zero on the Windows process CPU clock before CSV formatting. The corrected measurement uses `time.process_time_ns()` with adaptive batching. Nanosecond units do not imply nanosecond clock resolution. After one warm-up call and calibration, the script measures seven equal-size batches. Each recorded batch must take at least 0.25 CPU seconds. The CSV reports the median CPU seconds per call, the minimum and maximum batch averages, the number of calls per batch, and the number of batches. Scientific notation preserves small durations without assigning an artificial positive floor.

Each timed call performs `perspective_r2_value(points, anchor)` in full. This includes validation, anchor reconstruction, reciprocals, box decomposition, weighted integration, and Python call and loop overhead. Input construction, subdivision and Monte Carlo comparisons, and file writing are outside the timed interval. The raw single-call `PerspectiveResult.cpu_seconds` field remains a diagnostic and may still be zero on a coarse clock.

The reference medians recorded on 3 December 2026 are 0.205994 ms, 0.236511 ms, and 0.289917 ms for the three-, four-, and five-point examples. All non-timing CSV entries match the previous reference file. The metadata preserves all seven batch measurements for each example and the SHA-256 hashes of the evaluator sources.

## Scope of the reproduction

These commands reproduce the three example rows in `verification_results.csv` with the transparent z-sweep implementation. The article's separate tree-free benchmark tables used a different implementation and environment. These new measurements do not replace those table entries. The higher-dimensional and DTLZ2 benchmark scripts and the remaining comparison outputs still require a separate repository audit. This repository does not yet provide a complete reproduction of every experiment in the article and supplement.

The compiled standalone report is retained as `integral_r2_tchebycheff_perspective_report.pdf`. Its LaTeX source is not currently included in this repository.

## Assistance disclosure

OpenAI Codex (Astra Max) assisted with the CPU timing correction, timing statistics, and reproduction checks for this revision. The author remains responsible for the code and results.
