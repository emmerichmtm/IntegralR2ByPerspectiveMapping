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

These commands reproduce the three example rows in `verification_results.csv` with the transparent z-sweep implementation. The article's separate tree-free benchmark tables used a different implementation and environment. These new measurements do not replace those table entries. The recovered evaluators and comparison tables described below now cover the reported two-, three-, and four-dimensional implementation checks. The original measurements are retained alongside a separately recorded rerun. The supplement's CPU-time label for the subdivision table still requires review because the recovered driver measures elapsed wall time.

The compiled standalone report is retained as `integral_r2_tchebycheff_perspective_report.pdf`. Its LaTeX source is not currently included in this repository.

## Restored implementations and comparison files

The original Overleaf package `EVCO_IntegralR2_v20260717_045005_package.zip` contained the missing programs under longer filenames. The evaluator sources, original benchmark drivers, four comparison CSV files, and two output transcripts have been restored without modification. Their SHA-256 hashes and the archive hash are recorded in `reproducibility/restoration_manifest.json`.

The article's filenames now work through small compatibility wrappers. `integral_r2_3d.py` exposes `integral_r2_tree_free.py`, and `integral_r2_4d.py` exposes `integral_r2_tree_free_4d.py`. `benchmark_dtlz2.py` calls the functions in `benchmark_integral_r2_dtlz2.py`. `verify_complexity_gadgets.py` runs the existing `sanity_checks.py`.

After installing the pinned environment described above, use that environment's Python executable for these commands.

```bash
python -m unittest -v test_perspective_timing test_restored_evaluators
python reproduce_comparison_tables.py --suite all --output-dir reproduced/all
python verify_complexity_gadgets.py
```

To run only the two-dimensional verification and the three- and four-dimensional DTLZ2 benchmarks, use `python benchmark_dtlz2.py --output-dir reproduced/dtlz2`. The compatibility driver and the full comparison runner keep the archived reference files intact. The original benchmark drivers are also retained for inspection, but their original entry points write into the repository directory.

The full comparison runner checks 22 rows against the recovered numerical results with relative tolerance `1e-10` and absolute tolerance `1e-12`. It also checks the published decomposition into 11 boxes with hypervolume 128. The DTLZ2 fronts use the original base seed 20260717 plus the dimension. Every size is a prefix of the same sampled front. The runner records source hashes, dependencies, sampling details, and timing methods in `comparison_metadata.json`. The separate tests cover symmetric singleton values, zero padding with ties and dominated points, and the absence of overlap in the published box decomposition.

The following reference files correspond to the reported comparisons.

- `integral_r2_2d_verification_v20260717_045005.csv` contains the five two-dimensional verification rows.
- `integral_r2_3d_dtlz2_cpu_v20260717_045005.csv` contains the five three-dimensional DTLZ2 rows.
- `integral_r2_4d_dtlz2_cpu_v20260717_045005.csv` contains the five four-dimensional DTLZ2 rows.
- `integral_r2_3d_subdivision_results.csv` contains the four independent subdivision comparisons.
- `EVCO_dtlz2_verification_output_v20260717_045005.txt` preserves the original DTLZ2 output and environment header.
- `three_dimensional_subdivision_output.txt` preserves the subdivision output, the 11-box decomposition, and the three additional four-dimensional simplex examples.

The rerun under `reproducibility/rerun-20261203` contains five regenerated CSV files and their metadata. The simplex example CSV is regenerated from the restored driver and checked against the three rows in the original text transcript. It is not presented as a recovered historical CSV.

The historical transcripts identify CPython 3.13.5, NumPy 2.3.5, and a Linux environment. They do not record the historical Shapely or GEOS versions. The current rerun uses the pinned CPython 3.12.2, NumPy 2.3.5, and Shapely 2.1.2 environment. Timing values depend on the machine and are not compared for equality. The DTLZ2 driver measures process CPU time. The subdivision driver and the additional simplex examples measure elapsed wall time with `time.perf_counter`. These distinctions are preserved in the metadata.

## Assistance disclosure

OpenAI Codex (Astra Max) assisted with the CPU timing correction, timing statistics, and reproduction checks for this revision. The author remains responsible for the code and results.
