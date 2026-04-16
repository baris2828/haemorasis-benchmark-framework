"""Compare statistical precision of WiMi (n=100) vs Haemorasis (n=10,000).

The clinically relevant estimator here is the proportion of white blood
cells -- wbc_fraction = WBC / (WBC + RBC). Its 95 % Wilson score interval
narrows like 1/sqrt(n), so the two sample sizes differ by roughly sqrt(100)
= 10x in precision. This module quantifies that gap, writes a JSON summary,
renders a comparison plot, and optionally runs a Monte Carlo replication
study to show the gap holds under sampling noise.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

import numpy as np

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    _HAS_MPL = True
except ImportError:  # pragma: no cover - optional dep at report time
    _HAS_MPL = False

try:
    from scipy import stats
    _HAS_SCIPY = True
except ImportError:  # pragma: no cover - fallback only
    _HAS_SCIPY = False


def _z_score(alpha: float) -> float:
    if _HAS_SCIPY:
        return float(stats.norm.ppf(1 - alpha / 2))
    # Hardcoded fallback for alpha = 0.05 only
    if abs(alpha - 0.05) < 1e-9:
        return 1.959963984540054
    raise RuntimeError("scipy is required for non-default alpha")


def wilson_ci(successes: int, n: int, alpha: float = 0.05) -> tuple[float, float]:
    """Wilson score interval for a binomial proportion."""
    if n <= 0:
        return (0.0, 0.0)
    z = _z_score(alpha)
    phat = successes / n
    denom = 1 + z * z / n
    centre = (phat + z * z / (2 * n)) / denom
    margin = z * np.sqrt(phat * (1 - phat) / n + z * z / (4 * n * n)) / denom
    return (max(0.0, centre - margin), min(1.0, centre + margin))


def compare_precision(
    n_wimi: int = 100,
    n_haemorasis: int = 10_000,
    true_wbc_frac: float = 0.03,
    alpha: float = 0.05,
) -> dict[str, Any]:
    wbc_wimi = int(round(n_wimi * true_wbc_frac))
    wbc_hae = int(round(n_haemorasis * true_wbc_frac))
    ci_wimi = wilson_ci(wbc_wimi, n_wimi, alpha)
    ci_hae = wilson_ci(wbc_hae, n_haemorasis, alpha)
    width_wimi = ci_wimi[1] - ci_wimi[0]
    width_hae = ci_hae[1] - ci_hae[0]
    return {
        "alpha": alpha,
        "true_wbc_fraction": true_wbc_frac,
        "wimi": {
            "n": n_wimi,
            "wbc_count": wbc_wimi,
            "estimate": wbc_wimi / n_wimi,
            "ci_95": list(ci_wimi),
            "ci_width": width_wimi,
        },
        "haemorasis": {
            "n": n_haemorasis,
            "wbc_count": wbc_hae,
            "estimate": wbc_hae / n_haemorasis,
            "ci_95": list(ci_hae),
            "ci_width": width_hae,
        },
        "precision_ratio_wimi_to_haemorasis": width_wimi / width_hae if width_hae else float("inf"),
    }


def monte_carlo_coverage(
    true_p: float = 0.03,
    n_wimi: int = 100,
    n_haemorasis: int = 10_000,
    n_trials: int = 2000,
    seed: int = 7,
) -> dict[str, Any]:
    """Draw Bernoulli samples and measure empirical CI width distribution."""
    rng = np.random.default_rng(seed)
    widths = {"wimi": [], "haemorasis": []}
    estimates = {"wimi": [], "haemorasis": []}
    for n, key in ((n_wimi, "wimi"), (n_haemorasis, "haemorasis")):
        for _ in range(n_trials):
            k = int(rng.binomial(n, true_p))
            lo, hi = wilson_ci(k, n)
            widths[key].append(hi - lo)
            estimates[key].append(k / n)
    return {
        "n_trials": n_trials,
        "true_p": true_p,
        "wimi": {
            "mean_ci_width": float(np.mean(widths["wimi"])),
            "sd_estimate": float(np.std(estimates["wimi"])),
        },
        "haemorasis": {
            "mean_ci_width": float(np.mean(widths["haemorasis"])),
            "sd_estimate": float(np.std(estimates["haemorasis"])),
        },
    }


def plot_ci_comparison(comparison: dict[str, Any], out_path: Path) -> None:
    if not _HAS_MPL:
        print("matplotlib not installed -- skipping plot")
        return
    labels = [f"WiMi (n={comparison['wimi']['n']})",
              f"Haemorasis (n={comparison['haemorasis']['n']:,})"]
    estimates = [comparison["wimi"]["estimate"], comparison["haemorasis"]["estimate"]]
    cis = [comparison["wimi"]["ci_95"], comparison["haemorasis"]["ci_95"]]
    lower = [e - ci[0] for e, ci in zip(estimates, cis)]
    upper = [ci[1] - e for e, ci in zip(estimates, cis)]
    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.errorbar(
        labels, estimates,
        yerr=np.array([lower, upper]),
        fmt="o", capsize=12, capthick=2, markersize=10, linewidth=2,
    )
    ax.axhline(comparison["true_wbc_fraction"], linestyle="--", alpha=0.5,
               label=f"true p = {comparison['true_wbc_fraction']:.3f}")
    ax.set_ylabel("Estimated WBC fraction")
    ax.set_title("95% Wilson CI: manual differential (WiMi) vs Haemorasis")
    ax.legend()
    ax.grid(axis="y", alpha=0.3)
    plt.tight_layout()
    fig.savefig(out_path, dpi=120)
    plt.close(fig)


def print_table(comparison: dict[str, Any]) -> None:
    print("\n=== Statistical Precision Comparison ===")
    header = f"{'Method':<22} {'n':>8} {'Estimate':>10} {'95% CI':>22} {'Width':>10}"
    print(header)
    print("-" * len(header))
    for key, label in (("wimi", "WiMi (manual)"), ("haemorasis", "Haemorasis")):
        d = comparison[key]
        ci = d["ci_95"]
        print(f"{label:<22} {d['n']:>8,} {d['estimate']:>10.4f} "
              f"[{ci[0]:.4f}, {ci[1]:.4f}] {d['ci_width']:>10.4f}")
    ratio = comparison["precision_ratio_wimi_to_haemorasis"]
    print(f"\nWiMi CI is {ratio:.1f}x wider than Haemorasis CI.")


def run(out_dir: Path, true_wbc_frac: float = 0.03,
        n_wimi: int = 100, n_haemorasis: int = 10_000,
        mc_trials: int = 2000) -> dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    comparison = compare_precision(n_wimi, n_haemorasis, true_wbc_frac)
    mc = monte_carlo_coverage(true_wbc_frac, n_wimi, n_haemorasis, mc_trials)
    comparison["monte_carlo"] = mc

    with open(out_dir / "statistical_comparison.json", "w") as f:
        json.dump(comparison, f, indent=2)
    plot_ci_comparison(comparison, out_dir / "ci_comparison.png")
    print_table(comparison)
    print(f"\nMonte Carlo mean CI width over {mc['n_trials']} trials:")
    print(f"  WiMi:       {mc['wimi']['mean_ci_width']:.4f}  (sd of estimate: {mc['wimi']['sd_estimate']:.4f})")
    print(f"  Haemorasis: {mc['haemorasis']['mean_ci_width']:.4f}  (sd of estimate: {mc['haemorasis']['sd_estimate']:.4f})")
    return comparison


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=Path("evaluations"))
    p.add_argument("--true-wbc-frac", type=float, default=0.03)
    p.add_argument("--n-wimi", type=int, default=100)
    p.add_argument("--n-haemorasis", type=int, default=10_000)
    p.add_argument("--mc-trials", type=int, default=2000)
    args = p.parse_args()
    run(args.out, args.true_wbc_frac, args.n_wimi, args.n_haemorasis, args.mc_trials)


if __name__ == "__main__":
    main()
