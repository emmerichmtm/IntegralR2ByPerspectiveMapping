"""Compare sampled 3-D Lame fronts with continuous integral-R2 references.

Front construction: Emmerich and Deutz (2007), Sections 4 and 5,
https://doi.org/10.1007/978-3-540-70928-2_68.
All R2 values use coordinate measure dw1 dw2 on the simplex, whose mass is 1/2.
The continuous references are numerical integrals of an exact envelope formula.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import platform
from datetime import datetime, timezone
from functools import lru_cache
from pathlib import Path

import mpmath as mp
import numpy as np
import scipy
from scipy.integrate import quad

from benchmark_integral_r2_dtlz2 import sample_dtlz2_front
from integral_r2_tree_free import integral_r2_3d

FRONTS = ((0.5, "convex"), (1.0, "linear"), (2.0, "concave"))
SIZES = (20, 50, 100, 200, 500)
SEEDS = tuple(range(20260720, 20260750))
REFERENCE_UNCERTAINTY = 4e-13
ROOT = Path(__file__).resolve().parent


def front_from_sphere(sphere: np.ndarray, gamma: float) -> np.ndarray:
    """Apply the Lame power map to nonnegative unit-sphere points."""
    if not math.isfinite(gamma) or gamma <= 0:
        raise ValueError("gamma must be positive and finite")
    sphere = np.asarray(sphere, dtype=float)
    if (sphere.ndim != 2 or sphere.shape[1] != 3
            or not np.isfinite(sphere).all() or (sphere < 0).any()
            or not np.allclose(np.sum(sphere * sphere, axis=1), 1, atol=2e-14, rtol=0)):
        raise ValueError("expected nonnegative points on the 3-D unit sphere")
    return sphere ** (2.0 / gamma)


def continuous_envelope(weights, gamma: float) -> float:
    """Return min_{p in F_gamma} max_i w_i p_i, including zero weights."""
    if not math.isfinite(gamma) or gamma <= 0:
        raise ValueError("gamma must be positive and finite")
    weights = tuple(map(float, weights))
    if len(weights) < 2 or any(not math.isfinite(w) or w < 0 for w in weights):
        raise ValueError("expected at least two finite nonnegative weights")
    smallest = min(weights)
    if smallest == 0:
        return 0.0
    # Scaling by the smallest weight avoids inverse powers of tiny weights.
    return smallest / math.fsum((smallest / w) ** gamma for w in weights) ** (1.0 / gamma)


@lru_cache(maxsize=None)
def legendre_rule(order: int, dps: int):
    with mp.workdps(dps):
        nodes, weights = mp.gauss_quadrature(order, "legendre")
        return tuple((nodes[i] + 1) / 2 for i in range(order)), tuple(weights[i] / 2 for i in range(order))


def sector_reference(gamma: float, order: int, dps: int):
    """Integrate six symmetric weight sectors by high-precision Gauss-Legendre.

    On w1 <= w2 <= w3, let w=(uv,u,1)/(1+u+uv). The coordinate
    Jacobian is u/(1+u+uv)^3. For gamma=1/2, substitute u=s^2,v=t^2
    to remove endpoint square roots. The resulting integrands are smooth on
    the closed unit square for all three exponents used in this experiment.
    """
    with mp.workdps(dps):
        nodes, weights = legendre_rule(order, dps)
        g = mp.mpf(gamma)
        if g == mp.mpf("0.5"):
            def f(s, t):
                return 24 * s**5 * t**3 / ((1 + s*s + s*s*t*t)**4 * (1 + t + s*t)**2)
        else:
            def f(u, v):
                return 6 * u*u*v / ((1 + u + u*v)**4 * (1 + v**g + (u*v)**g)**(1/g))
        return mp.fsum(weights[i] * mp.fsum(weights[j] * f(u, v) for j, v in enumerate(nodes))
                       for i, u in enumerate(nodes))


def simplex_reference(gamma: float) -> tuple[float, float]:
    """Independently integrate the full simplex by adaptive QUADPACK quadrature.

    Use w=(a,(1-a)b,(1-a)(1-b)), with coordinate Jacobian 1-a.
    The returned error indicator adds the outer estimate to the largest
    inner estimate. It is an estimate, not a certified mathematical bound.
    """
    inner_errors = []

    def outer(a):
        def inner(b):
            return (1-a) * continuous_envelope((a, (1-a)*b, (1-a)*(1-b)), gamma)
        value, error = quad(inner, 0, 1, epsabs=2e-13, epsrel=2e-13, limit=300)
        inner_errors.append(error)
        return value

    value, error = quad(outer, 0, 1, epsabs=2e-13, epsrel=2e-13, limit=300)
    return value, error + max(inner_errors)


def compute_references():
    rows = []
    for gamma, shape in FRONTS:
        coarse = sector_reference(gamma, 48, 50)
        fine = sector_reference(gamma, 96, 70)
        direct, error = simplex_reference(gamma)
        with mp.workdps(70):
            refinement = abs(coarse - fine)
            assert refinement < mp.mpf("1e-35")
            assert abs(float(fine) - direct) < REFERENCE_UNCERTAINTY
            assert error < REFERENCE_UNCERTAINTY
            rows.append({
                "gamma": gamma, "front": shape, "r2_reference": float(fine),
                "sector_order48_dps50": mp.nstr(coarse, 45),
                "sector_order96_dps70": mp.nstr(fine, 60),
                "sector_refinement_difference": mp.nstr(refinement, 12),
                "simplex_adaptive_value": direct,
                "simplex_error_indicator": error,
                "absolute_method_difference": abs(float(fine)-direct),
                "estimated_absolute_uncertainty": REFERENCE_UNCERTAINTY,
            })
        print(f"{shape}: continuous R2 = {float(fine):.15g}", flush=True)
    return rows


def write_csv(path: Path, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def hash_file(path: Path) -> str:
    """Hash UTF-8 text with normalized LF endings across Git checkout settings."""
    return hashlib.sha256(path.read_text(encoding="utf-8").encode("utf-8")).hexdigest()


def run(output_dir: Path):
    output_dir.mkdir(parents=True, exist_ok=True)
    references = compute_references()
    ref_by_gamma = {row["gamma"]: row["r2_reference"] for row in references}
    trials = []
    input_hashes = []
    max_residual = 0.0
    for seed in SEEDS:
        sphere = sample_dtlz2_front(max(SIZES), 3, seed)
        input_hashes.append({"seed": seed, "sphere_float64_le_sha256":
                             hashlib.sha256(np.asarray(sphere, dtype="<f8").tobytes()).hexdigest()})
        for gamma, shape in FRONTS:
            points = front_from_sphere(sphere, gamma)
            residual = float(np.max(np.abs(np.sum(points**gamma, axis=1)-1)))
            max_residual = max(max_residual, residual)
            assert residual < 3e-14
            assert np.min(points) > 0
            previous = math.inf
            for n in SIZES:
                value = integral_r2_3d(points[:n])
                reference = ref_by_gamma[gamma]
                gap = value-reference
                assert gap > REFERENCE_UNCERTAINTY
                assert value <= previous + 1e-12
                previous = value
                trials.append({"front": shape, "gamma": gamma, "seed": seed, "n": n,
                               "r2": value, "r2_reference": reference,
                               "absolute_gap": gap, "relative_gap_percent": 100*gap/reference})
    summary = []
    for gamma, shape in FRONTS:
        for n in SIZES:
            values = np.array([r["r2"] for r in trials if r["gamma"] == gamma and r["n"] == n])
            assert len(values) == len(SEEDS)
            reference = ref_by_gamma[gamma]
            mean = float(values.mean())
            summary.append({"front": shape, "gamma": gamma, "n": n, "replicates": len(values),
                            "r2_reference": reference, "mean_r2": mean,
                            "sample_sd_r2": float(values.std(ddof=1)),
                            "mean_absolute_gap": mean-reference,
                            "mean_relative_gap_percent": 100*(mean-reference)/reference,
                            "sample_sd_relative_gap_percent": 100*float(values.std(ddof=1))/reference,
                            "min_r2": float(values.min()), "max_r2": float(values.max())})
    # Compare the five originally published DTLZ2 rows with their front reference.
    historical = []
    with (ROOT / "integral_r2_3d_dtlz2_cpu_v20260717_045005.csv").open(newline="") as handle:
        for row in csv.DictReader(handle):
            actual = next(r["r2"] for r in trials if r["gamma"] == 2 and r["seed"] == SEEDS[0] and r["n"] == int(row["n"]))
            assert math.isclose(actual, float(row["r2"]), rel_tol=1e-12, abs_tol=1e-14)
            reference = ref_by_gamma[2]
            historical.append({"n": int(row["n"]), "published_r2": float(row["r2"]),
                               "rerun_r2": actual, "r2_reference": reference,
                               "absolute_gap": actual-reference,
                               "relative_gap_percent": 100*(actual-reference)/reference})

    write_csv(output_dir / "lame_3d_references.csv", references)
    write_csv(output_dir / "lame_3d_trials.csv", trials)
    write_csv(output_dir / "lame_3d_summary.csv", summary)
    write_csv(output_dir / "dtlz2_3d_published_gaps.csv", historical)
    sources = ["benchmark_lame_3d.py", "benchmark_integral_r2_dtlz2.py",
               "integral_r2_tree_free.py", "integral_r2_perspective.py",
               "requirements-verification.txt", "requirements-lame.txt", "test_lame_3d.py",
               "integral_r2_3d_dtlz2_cpu_v20260717_045005.csv"]
    metadata = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "python": platform.python_version(), "platform": platform.platform(),
        "numpy": np.__version__, "scipy": scipy.__version__, "mpmath": mp.__version__,
        "source_doi": "10.1007/978-3-540-70928-2_68",
        "front": "F_gamma = {p >= 0: sum_i p_i**gamma = 1}, with three objectives",
        "shape_convention": "gamma 1/2 is convex, gamma 1 is linear, gamma 2 is concave for minimization",
        "ideal_point": [0, 0, 0], "axis_intercepts": [1, 1, 1],
        "measure": "unnormalised coordinate measure dw1 dw2 on Delta_2, total mass 1/2",
        "normalized_average_multiplier": 2,
        "sampling": "v=abs(Z)/norm(Z), Z~N(0,I_3), p_i=v_i**(2/gamma). No axis endpoints are added.",
        "surface_uniformity": "Uniform surface area only for gamma=2. The other fronts use the stated power-map pushforward.",
        "rng": "numpy.random.default_rng (PCG64)", "seeds": SEEDS, "sizes": SIZES,
        "coupling": "Each replicate uses nested prefixes. The same sphere sample is used across all three exponents.",
        "input_hashes": input_hashes, "max_front_equation_residual": max_residual,
        "references": references,
        "reference_uncertainty_note": "4e-13 is a conservative numerical estimate informed by quadrature error indicators and method agreement. It is not a certified bound.",
        "sector_formula": "6 integral_0^1 integral_0^1 u^2*v/((1+u+u*v)^4*(1+v^gamma+(u*v)^gamma)^(1/gamma)) dv du",
        "gamma_half_substitution": "u=s^2,v=t^2, giving numerator 24*s^5*t^3 and denominator (1+s^2+s^2*t^2)^4*(1+t+s*t)^2",
        "text_hash_format": "SHA-256 of UTF-8 text with LF line endings. Binary input hashes use little-endian float64 bytes.",
        "source_sha256": {name: hash_file(ROOT/name) for name in sources},
        "output_sha256": {p.name: hash_file(p) for p in sorted(output_dir.glob("*.csv"))},
        "checks": {"all_450_trial_gaps_positive": True, "all_nested_prefixes_monotone": True,
                   "front_equation_checked": True, "five_historical_dtlz2_values_reproduced": True},
    }
    (output_dir / "lame_3d_metadata.json").write_text(json.dumps(metadata, indent=2)+"\n", encoding="utf-8", newline="\n")
    print(f"Wrote {len(trials)} trial rows and {len(summary)} summary rows to {output_dir}", flush=True)
    return summary


def check_results(actual_dir: Path, expected_dir: Path):
    """Compare scientific columns while allowing environment and timestamp changes."""
    for directory in (actual_dir, expected_dir):
        metadata = json.loads((directory / "lame_3d_metadata.json").read_text(encoding="utf-8"))
        for filename, digest in metadata["source_sha256"].items():
            assert hash_file(ROOT/filename) == digest, (directory, "source hash", filename)
        for filename, digest in metadata["output_sha256"].items():
            assert hash_file(directory/filename) == digest, (directory, "output hash", filename)
    count = 0
    for filename in ("lame_3d_references.csv", "lame_3d_trials.csv", "lame_3d_summary.csv", "dtlz2_3d_published_gaps.csv"):
        with (actual_dir/filename).open(newline="") as handle:
            actual = list(csv.DictReader(handle))
        with (expected_dir/filename).open(newline="") as handle:
            expected = list(csv.DictReader(handle))
        assert len(actual) == len(expected), filename
        for a, b in zip(actual, expected):
            assert a.keys() == b.keys(), filename
            for key in a:
                try:
                    av, bv = float(a[key]), float(b[key])
                except ValueError:
                    assert a[key] == b[key], (filename, key)
                else:
                    assert math.isfinite(av) and math.isfinite(bv)
                    assert math.isclose(av, bv, rel_tol=1e-10, abs_tol=1e-12), (filename, key, av, bv)
            count += 1
    print(f"Verified {count} reference, trial, summary, and historical-comparison rows.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=Path("reproduced/lame-3d"))
    parser.add_argument("--check-against", type=Path)
    args = parser.parse_args()
    run(args.output_dir)
    if args.check_against:
        check_results(args.output_dir, args.check_against)


if __name__ == "__main__":
    main()
