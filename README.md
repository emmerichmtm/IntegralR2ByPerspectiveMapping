# Tchebycheff Shadow Perspective Mapping for Integral R2

This directory contains a compiled standalone report and Python verification code for computing the integral R2 indicator by the Tchebycheff shadow perspective mapping.

## Code and data for the ECJ revision

The code and data for revision ECJ-2026-265R1 are preserved in the [complete reproducibility snapshot](https://github.com/emmerichmtm/IntegralR2ByPerspectiveMapping/tree/3d56f2cfcc73602aeaca24f6579ee4dc47a69ee7). This snapshot contains all experiments and checks listed below. Use it when reproducing the article. The historical versions identify when each part was added and do not need to be assembled separately.

| Experiment or check | Files and recorded results | Historical version |
|---|---|---|
| Three-example verification and corrected CPU timings | `integral_r2_perspective.py`, `verification_results.csv`, and `verification_results.metadata.json` | [b0d4f4821ac0](https://github.com/emmerichmtm/IntegralR2ByPerspectiveMapping/tree/b0d4f4821ac0b1fa86e69ca7a5b4f16aa2b043b2) |
| Restored evaluators and comparison tables | `reproduce_comparison_tables.py`, `reproducibility/restoration_manifest.json`, and `reproducibility/rerun-20261203` | [7f29c5e0436f](https://github.com/emmerichmtm/IntegralR2ByPerspectiveMapping/tree/7f29c5e0436fa00acea0fe12789ae6755bb29575) |
| Three-dimensional Lame fronts and continuous-front references | `benchmark_lame_3d.py` and `reproducibility/lame-3d-20261205` | [1cb80a7f257d](https://github.com/emmerichmtm/IntegralR2ByPerspectiveMapping/tree/1cb80a7f257d3b9a1b357aa6c8c886b95ffbbebe) |
| Three-dimensional HV and R2 scaling from 100 to 800 points | `benchmark_lame_scaling.py`, `plot_lame_scaling.py`, and `reproducibility/lame-scaling-20261205` | [2f275d6d60b6](https://github.com/emmerichmtm/IntegralR2ByPerspectiveMapping/tree/2f275d6d60b607fcb9ff84ac3245e7cde49341a9) |
| Four-dimensional HV and R2 scaling with the CCCG 2012 sweep | `integral_r2_hv4d_2012.py`, `benchmark_lame_4d_scaling.py`, and `reproducibility/lame-4d-scaling-20261205` | [fb5fca239b1a](https://github.com/emmerichmtm/IntegralR2ByPerspectiveMapping/tree/fb5fca239b1afbb8e52f4a6560fde452aaca5747) |
| Independent exact zero-padding check | `sanity_checks.py`, `test_exact_padding.py`, and `reproducibility/padding-check-20261206` | [3d56f2cfcc73](https://github.com/emmerichmtm/IntegralR2ByPerspectiveMapping/tree/3d56f2cfcc73602aeaca24f6579ee4dc47a69ee7) |

The sections below give the reproduction commands, pinned Python and dependency versions, random seeds, input and source hashes, raw timing batches, and compute environments. They distinguish the transparent z-sweep verification from the tree-free benchmarks, the historical measurements from later reruns, and elapsed wall time from process CPU time. The three-dimensional scaling section supplies the refreshed 100-point measurements used in the article. The four-dimensional scaling section supplies the signed-sweep results and keeps the earlier nested-evaluator measurements separate.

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

These commands reproduce the three example rows in `verification_results.csv` with the transparent z-sweep implementation. The article's separate tree-free benchmark tables used a different implementation and environment. These new measurements do not replace those table entries. The recovered evaluators and comparison tables described below now cover the reported two-, three-, and four-dimensional implementation checks. The original measurements are retained alongside a separately recorded rerun. The supplementary Table S2 caption was corrected on 5 December 2026 to identify elapsed wall time, consistent with the recovered driver.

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

## Independent exact zero-padding check

`sanity_checks.py` now constructs the zero-padded reciprocal-diagonal instances in dimensions 2 through 6 and evaluates each instance independently with `fractions.Fraction`. The validator partitions reciprocal space at every finite box endpoint and integrates the uncovered cells with the weighted corner formula. Infinite endpoints remain symbolic. The independent evaluator does not call the two-dimensional diagonal formula or use the padding identity.

The comparison distinguishes the unnormalised integral `R2` from the simplex-normalized average `R2bar = (N-1)! R2`. The normalized identity is `R2bar_N = (2/N) R2bar_2`. The corresponding unnormalised factor is `2/(N!)`. A mismatch raises an assertion before any success message is printed.

Run the following commands with Python 3.12.2. These checks use only the standard library.

```bash
python -m unittest -v test_exact_padding
python verify_complexity_gadgets.py
```

The five new regression tests cover analytic singleton values, normalization, multiple rational fronts, duplicate and dominated points, zero coordinates, and rejection of an incorrect independent result. Exact fractions, input points, source hashes, environment details, and the recorded check and test output are stored under `reproducibility/padding-check-20261206`. All five new tests and the nineteen existing evaluator and benchmark tests passed together. The historical benchmark data and timings are unchanged.

## Three-dimensional Lame front benchmarks

`benchmark_lame_3d.py` compares finite samples with continuous-front integral R2 values using the construction of [Emmerich and Deutz (2007), Test Problems Based on Lame Superspheres](https://doi.org/10.1007/978-3-540-70928-2_68), Sections 4 and 5. Their original MATLAB implementations are linked from the [authors' code page](https://moda.liacs.nl/index.php?page=code).

The fronts are `F_gamma = {p >= 0: p1^gamma + p2^gamma + p3^gamma = 1}`. Under the paper's minimization convention, gamma 1/2, 1, and 2 give convex, linear, and concave fronts, respectively. All fronts use ideal point `(0,0,0)` and unit axis intercepts. The gamma 2 front is the positive part of the DTLZ2 unit sphere.

For positive simplex weights, the exact lower envelope is `tau_gamma(w) = (sum_i w_i^(-gamma))^(-1/gamma)`. It is zero on the simplex boundary. If all weighted coordinates are at most `t`, then `1 = sum_i p_i^gamma <= t^gamma sum_i w_i^(-gamma)`. Equality is attained by `p_i = tau_gamma(w)/w_i`. Integrating this envelope gives the continuous-front reference. All values use the unnormalised coordinate measure `dw1 dw2`, with simplex mass 1/2. Multiply by 2 to obtain the normalized average.

The reference calculation uses six symmetric weight sectors. In the sector `w1 <= w2 <= w3`, write `w=(uv,u,1)/(1+u+uv)` for `u,v` in `[0,1]`. Its coordinate Jacobian is `u/(1+u+uv)^3`. The resulting square integral has integrand `6*u^2*v/((1+u+uv)^4*(1+v^gamma+(uv)^gamma)^(1/gamma))`. For gamma 1/2, substituting `u=s^2,v=t^2` removes endpoint square roots. The script compares tensor Gauss-Legendre rules with 48 nodes per coordinate at 50 decimal digits and 96 nodes per coordinate at 70 digits. It independently checks the full simplex with adaptive QUADPACK quadrature using `w=(a,(1-a)b,(1-a)(1-b))` and Jacobian `1-a`.

The numerical reference values are 0.0112368286763206, 0.0300809452822623, and 0.0452955250400648 for gamma 1/2, 1, and 2. A conservative estimated absolute uncertainty of `4e-13` covers the adaptive quadrature error indicators and method differences. This is a numerical uncertainty estimate, not a certified mathematical error bound or a claim that the decimal references are exact.

Each of 30 independent replicates uses `numpy.random.default_rng(seed)` with seeds 20260720 through 20260749. Draw 500 three-dimensional standard normal vectors, take their absolute values, normalize their Euclidean lengths to obtain `v`, and map to `p_i=v_i^(2/gamma)`. The sample sizes are 20, 50, 100, 200, and 500, using nested prefixes and the same underlying `v` for all three exponents. The sphere samples are uniform in surface area. The other fronts use the stated power-map distribution. No axis endpoints are added. The first concave replicate reproduces all five previously published three-dimensional DTLZ2 values.

Install the extra pinned quadrature dependencies in the existing Python 3.12.2 environment. Run the following commands with that environment's Python executable.

```bash
python -m pip install -r requirements-lame.txt
python -m unittest -v test_lame_3d test_restored_evaluators test_perspective_timing
python benchmark_lame_3d.py --output-dir reproduced/lame-3d --check-against reproducibility/lame-3d-20261205
```

The reference run is stored under `reproducibility/lame-3d-20261205`. It contains the 450 individual trial rows, 15 summary rows with means and sample standard deviations, three continuous references with quadrature diagnostics, and five comparisons for the published DTLZ2 rows. The metadata records the sampling law, all seeds, input hashes, source hashes, dependency versions, and output hashes. Text-file hashes use UTF-8 with LF line endings so Git checkout settings do not change them. Every observed gap is positive, and each nested sequence is nonincreasing in R2. The checker verifies the source and output hashes and compares 473 scientific rows with relative tolerance `1e-10` and absolute tolerance `1e-12`.

These experiments measure finite-set approximation of the continuous fronts. The results depend on both front geometry and the stated sampling distribution. The existing CPU timing measurements are retained unchanged.

## HV and integral R2 timings on 100-point Lame fronts

`benchmark_lame_hv_r2.py` measures one 100-point sample per front with seed 20260720. These are the first 100 points of the same sampled fronts used above. All three shapes use the same underlying sphere points. Hypervolume uses the common reference point `(1,1,1)`, which is the true nadir point of all three fronts. Integral R2 uses the ideal point `(0,0,0)` and the unnormalised coordinate simplex measure.

Both Python evaluators use the existing `integral_r2_tree_free.emit_boxes_3d` routine. For minimization HV, the corners are `r-p` and the emitted boxes contribute their ordinary volumes. R2 uses the unchanged reciprocal transformation and weighted box calculation in `integral_r2_tree_free.integral_r2_3d`. Complete timed calls include input conversion, reference checks, coordinate transformation, sorting, box emission, and summation. Sampling, correctness checks, warm-up, calibration, and file writing are excluded.

After adaptive calibration, each indicator is measured in seven equal-size batches, with every retained batch lasting at least 0.25 process CPU seconds. The table reports the median per-call time. The stored run used CPython 3.12.2 and NumPy 2.3.5 on Windows 11 with an AMD Ryzen 7 5800H processor. Both indicator routines are single-threaded. These results describe the two repository implementations on this machine.

| Front | HV | Integral R2 | Median HV CPU (ms) | Median R2 CPU (ms) |
|---|---:|---:|---:|---:|
| Convex | 0.97806996 | 0.01411874 | 1.465 | 4.028 |
| Linear | 0.77362947 | 0.03337136 | 1.526 | 4.150 |
| Concave | 0.39263215 | 0.05011130 | 1.465 | 4.150 |

Run the following commands with the pinned environment described above.

```bash
python -m pip install -r requirements-lame.txt
python -m unittest -v test_lame_hv_r2 test_lame_3d test_restored_evaluators test_perspective_timing
python benchmark_lame_hv_r2.py --output-dir reproduced/lame-hv-r2-100 --check-against reproducibility/lame-hv-r2-100-20261205
```

The archive contains all 300 sampled points, three result rows, 42 raw CPU batches, timing quartiles and ranges, source and output hashes, and machine and clock metadata. HV is checked by an independent direct slicing calculation. The three R2 values are checked against the previously stored samples. The checker verifies the samples, indicator values, file hashes, positive batch durations, and consistency of the reported timing medians. Timings are allowed to vary across machines and runs.

## HV and integral R2 scaling from 100 to 800 points

`benchmark_lame_scaling.py` extends the timing experiment to nested samples of 100, 200, 400, and 800 points per front. All sizes were measured in one new run with sampling seed 20260720. HV uses reference point `(1,1,1)`, and integral R2 uses ideal point `(0,0,0)`. The older 100-point archive above is retained. Table S7 in the supplementary material uses the 100-point measurements from this extended run.

The compute environment was 64-bit Windows 11 (build 26200) with an AMD Ryzen 7 5800H processor, 8 physical cores, 16 logical processors, and 15.86 GiB of OS-visible physical memory. The run used CPython 3.12.2 and NumPy 2.3.5. Both indicator routines are single-threaded. SciPy 1.16.3, mpmath 1.3.0, and Shapely 2.1.2 are also pinned in the reproduction environment. Matplotlib 3.10.7 creates the plots after timing. Complete package pins are in `requirements-lame-scaling.txt`.

The timing scope and seven-batch procedure are the same as above. Each retained batch lasts at least 0.25 process CPU seconds. The 12 front-size cases are shuffled with order seed 20261205, and the indicator measured first alternates between cases. Error bars show the interquartile range across timing batches for each fixed point set. They do not measure variation across independently sampled fronts.

| Front | Points | HV CPU (ms) | R2 CPU (ms) |
|---|---:|---:|---:|
| Convex | 100 | 1.343 | 3.418 |
| Convex | 200 | 2.930 | 7.080 |
| Convex | 400 | 6.836 | 16.602 |
| Convex | 800 | 13.184 | 33.203 |
| Linear | 100 | 1.404 | 3.906 |
| Linear | 200 | 2.563 | 7.324 |
| Linear | 400 | 6.104 | 15.137 |
| Linear | 800 | 13.184 | 31.250 |
| Concave | 100 | 1.343 | 3.662 |
| Concave | 200 | 2.563 | 7.080 |
| Concave | 400 | 5.859 | 15.137 |
| Concave | 800 | 12.695 | 31.250 |

![HV and integral R2 CPU scaling](reproducibility/lame-scaling-20261205/lame-hv-r2-scaling.png)

The dashed guide is proportional to `n log2(n)` and is anchored to the HV median at 100 points in each panel. Ordinary least-squares fits of log median time against log point count give HV slopes of 1.111, 1.095, and 1.092 for convex, linear, and concave fronts. The corresponding R2 slopes are 1.107, 1.005, and 1.038. Increasing the sample size eightfold multiplies the measured HV time by 9.39 to 9.82 and the R2 time by 8.00 to 9.71. The growth is close to linear over this measured range and is compatible with the `O(n log n)` upper bound. These four sizes and one nested sample per shape do not establish an asymptotic rate.

Run the following commands in the pinned Python 3.12.2 environment. On Windows, use the corresponding `.venv\Scripts\python.exe` path if the environment is not activated.

```bash
python -m pip install -r requirements-lame-scaling.txt
python -m unittest -v test_lame_hv_r2 test_lame_3d test_restored_evaluators test_perspective_timing
python benchmark_lame_scaling.py --output-dir reproduced/lame-scaling --check-against reproducibility/lame-scaling-20261205
python plot_lame_scaling.py --data-dir reproducibility/lame-scaling-20261205 --output-stem reproduced/lame-scaling/lame-hv-r2-scaling
```

The last command redraws the published figure from the stored measurements. Use `--data-dir reproduced/lame-scaling` to plot a new run instead. PDF, PNG, and SVG versions are produced without additional timing calls.

The archive contains 2400 sampled points, 12 pairs of indicator values, 168 raw CPU batches, timing quartiles and ranges, six fitted slopes and doubling-ratio records, input and source hashes, and machine and clock metadata. Each size takes the first `n` stored points from its front. All 12 HV values agree with independent direct slicing. The six R2 values at 100 and 200 points match the earlier experiment, and the nested indicator values are monotone. The checker recomputes all values and verifies the samples, hashes, raw durations, quartiles, and fitted slopes. Reproduction checks compare values and samples while allowing CPU timings and slopes to vary across runs.

## Four-dimensional Lame supersphere timings with the CCCG 2012 sweep

`benchmark_lame_4d_scaling.py` extends the timing comparison to four dimensions using the same Lame construction of Emmerich and Deutz (2007). The fronts satisfy `sum_i p_i^gamma = 1`, with four nonnegative coordinates and gamma 1/2, 1, and 2 for the convex, linear, and concave cases. HV uses reference `(1,1,1,1)`. Integral R2 uses ideal point `(0,0,0,0)` and the unnormalised coordinate simplex measure of mass 1/6. These integral values are not normalized simplex averages.

The implementation uses a new Python signed-box adaptation of Algorithms 1 to 4 of [Guerreiro, Fonseca, and Emmerich, CCCG 2012](https://2012.cccg.ca/papers/paper70.pdf). Both timed indicators share this `O(n^2)` contribution sweep. The [algorithm note](HV4D_2012_SIGNED_BOXES.md) explains the signed indicator identity, the weighted adaptation, and the time and space bounds. The R2 wrapper requires finite strictly positive losses with finite reciprocals. The original nested four-dimensional evaluator and its historical results remain available.

For seed 20260721, 800 four-dimensional standard normal vectors are made nonnegative and normalized to the unit sphere. The power map `p_i = v_i^(2/gamma)` gives each front. All three shapes share the underlying sphere sample. The four sizes are nested prefixes of 100, 200, 400, and 800 points. No axis endpoints are added. This samples the sphere uniformly in surface area and uses the stated power-map distribution on the other fronts.

The experiment times complete indicator calls, including input conversion, reference checks, coordinate transformation, sorting, box emission, and summation. Sampling, correctness checks, warm-up, calibration, file writes, and plotting are outside the timed interval. Each reported time is the median of seven equal-size batches, with every retained batch lasting at least 0.25 process CPU seconds. The 12 front-size cases are shuffled with order seed 20261205, and the first indicator alternates between cases. Error bars show the interquartile range across timing batches for a fixed point set.

The recorded environment is CPython 3.12.2 on 64-bit Windows 11, build 26200, with an AMD Ryzen 7 5800H processor, 8 physical cores, 16 logical processors, and 15.86 GiB of physical memory visible to the operating system. The indicator routines are single-threaded. NumPy is version 2.3.5. The common verification environment also contains SciPy 1.16.3, mpmath 1.3.0, and Shapely 2.1.2. Matplotlib 3.10.7 creates the plots after timing. The clock is `time.process_time_ns`, backed by `GetProcessTimes()`. Its reported resolution is recorded separately from the retained batch durations. The pinned requirements include the complete plotting dependencies.

| Front | Points | HV | Integral R2 | HV CPU (ms) | R2 CPU (ms) |
|---|---:|---:|---:|---:|---:|
| Convex | 100 | 0.99692559 | 0.00240340 | 8.301 | 27.344 |
| Convex | 200 | 0.99791533 | 0.00221684 | 25.391 | 68.359 |
| Convex | 400 | 0.99855788 | 0.00202460 | 93.750 | 171.875 |
| Convex | 800 | 0.99896178 | 0.00183288 | 250.000 | 453.125 |
| Linear | 100 | 0.88974833 | 0.00626494 | 9.766 | 27.344 |
| Linear | 200 | 0.91021546 | 0.00590948 | 25.391 | 68.359 |
| Linear | 400 | 0.92509786 | 0.00567244 | 82.031 | 171.875 |
| Linear | 800 | 0.93464420 | 0.00548764 | 234.375 | 453.125 |
| Concave | 100 | 0.47767422 | 0.01168659 | 8.545 | 27.344 |
| Concave | 200 | 0.52604058 | 0.01017970 | 26.367 | 70.312 |
| Concave | 400 | 0.56980044 | 0.00948653 | 78.125 | 171.875 |
| Concave | 800 | 0.59832554 | 0.00906082 | 234.375 | 390.625 |

![Four-dimensional HV and integral R2 CPU scaling](reproducibility/lame-4d-scaling-20261205/lame-4d-hv-r2-scaling.png)

The dashed quadratic guide is anchored to the HV median at 100 points in each panel. Least-squares slopes of log median time against log point count are 1.662, 1.545, and 1.590 for HV on the convex, linear, and concave fronts. The corresponding R2 slopes are 1.348, 1.348, and 1.280. Increasing the sample size eightfold multiplies the measured HV time by 24.00 to 30.12 and the R2 time by 14.29 to 16.57. Growth is below quadratic over these four sizes. One nested sample per shape and this finite range do not establish an asymptotic rate. These measurements describe the two Python implementations on this machine and do not compare them with optimized compiled HV libraries.

Run the following commands with the pinned Python 3.12.2 environment. On Windows, use the corresponding `.venv\Scripts\python.exe` path if the environment is not activated.

```bash
python -m pip install -r requirements-lame-scaling.txt
python -m unittest -v test_hv4d_2012 test_lame_4d test_lame_hv_r2 test_lame_3d test_restored_evaluators test_perspective_timing
python benchmark_lame_4d_scaling.py --output-dir reproduced/lame-4d-scaling --check-against reproducibility/lame-4d-scaling-20261205
python plot_lame_4d_scaling.py --data-dir reproducibility/lame-4d-scaling-20261205 --output-stem reproduced/lame-4d-scaling/lame-4d-hv-r2-scaling
```

The last command redraws the published figure from the stored measurements. Use `--data-dir reproduced/lame-4d-scaling` to plot a new run instead. To recompute the recorded values and validate the stored timing statistics without rerunning the timing experiment, use the following command.

```bash
python benchmark_lame_4d_scaling.py --output-dir reproducibility/lame-4d-scaling-20261205 --validate-only --recompute-values
```

The archive contains 2400 sampled four-dimensional points, 12 pairs of indicator values, 168 raw CPU batches, timing quartiles and ranges, six fitted slopes and doubling-ratio records, input and source hashes, and the machine and clock metadata. Each size takes the first `n` stored points from its front. All 12 HV values agree with an independent coordinate-grid sweep within `1.2e-16`. All 12 R2 values agree with the separate nested evaluator within `1.4e-17`. The concave R2 values at 100 and 200 points also reproduce the historical DTLZ2 values. The checks verify the samples, source and output hashes, positive batch durations, quartiles, fitted slopes, and monotonic indicator values. Numerical reproduction tolerances are relative `1e-10` and absolute `1e-12`. CPU timings and slopes are allowed to vary across runs.

## Assistance disclosure

OpenAI Codex (Astra Max) assisted with the CPU timing correction, timing statistics, and reproduction checks for this revision. OpenAI Codex also assisted with the Lame front benchmark code, reference calculations, and verification. The author remains responsible for the code and results.
