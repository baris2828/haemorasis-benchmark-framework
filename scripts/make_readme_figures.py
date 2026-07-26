"""Generate the figures embedded in the README.

Unlike the pipeline output in ``evaluations/`` (which is gitignored and
regenerated on every run), these figures are written to ``docs/assets/`` and
are meant to be **committed**, so they render on GitHub.

Five figures are produced. The statistical ones reuse the tested primitives in
``src.statistical_comparison``; the montage reuses the renderer in
``generate_synthetic_data``:

  1. sample_montage.png        -- rendered smears: 100 sparse vs 10,000 packed cells
  2. ci_comparison.png         -- 95 % Wilson CI: WiMi (n=100) vs Haemorasis (n=10,000)
  3. ci_width_vs_n.png         -- CI width shrinking like 1/sqrt(n), the headline curve
  4. estimate_distribution.png -- Monte Carlo spread of the WBC-fraction estimate
  5. reproducibility.png       -- two independent counts of the same patient: do they agree?

Run from the repo root:

    python scripts/make_readme_figures.py
    python scripts/make_readme_figures.py --out docs/assets   # (default)
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

# Allow ``python scripts/make_readme_figures.py`` from anywhere by putting the
# repo root (the ``src`` package) and the scripts dir (``generate_synthetic_data``)
# on the import path.
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))  # repo root
sys.path.insert(0, str(Path(__file__).resolve().parent))         # scripts/

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from src.statistical_comparison import compare_precision, plot_ci_comparison  # type: ignore

# Shared visual identity for all README figures.
WIMI_COLOR = "#c1440e"        # WiMi / manual differential (n=100)
HAE_COLOR = "#1f6feb"         # Haemorasis (n=10,000)
TRUE_P = 0.03
N_WIMI = 100
N_HAEMORASIS = 10_000
Z95 = 1.959963984540054       # matches src.statistical_comparison._z_score(0.05)


def _wilson_width_theoretical(p: float, n: float, z: float = Z95) -> float:
    """Wilson-interval width at the *true* proportion p for sample size n.

    ``statistical_comparison.wilson_ci`` takes an integer success count, so its
    width jumps as ``round(p * n)`` steps between integers -- a sawtooth that
    obscures the scaling law. Evaluating the identical Wilson formula at a
    continuous p gives the smooth expected width. At the two operating points
    the two agree exactly, because 0.03*100 = 3 and 0.03*10,000 = 300 are whole
    numbers.
    """
    denom = 1.0 + z * z / n
    margin = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / denom
    return 2 * margin


def _style() -> None:
    plt.rcParams.update({
        "figure.dpi": 120,
        "font.size": 11,
        "axes.grid": True,
        "grid.alpha": 0.25,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })


def fig_ci_width_vs_n(out_path: Path) -> None:
    """CI width as a smooth function of sample size -- the 1/sqrt(n) argument."""
    ns = np.logspace(1, 5, 200)  # 10 .. 100,000, continuous
    widths = np.array([_wilson_width_theoretical(TRUE_P, n) for n in ns])

    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.plot(ns, widths, color="#444", linewidth=2, zorder=1)

    for n, color, label in (
        (N_WIMI, WIMI_COLOR, f"WiMi (n={N_WIMI})"),
        (N_HAEMORASIS, HAE_COLOR, f"Haemorasis (n={N_HAEMORASIS:,})"),
    ):
        w = _wilson_width_theoretical(TRUE_P, n)
        ax.scatter([n], [w], color=color, s=90, zorder=3, label=label)
        ax.annotate(f"width = {w:.3f}", (n, w),
                    textcoords="offset points", xytext=(10, 8), color=color)

    ax.set_xscale("log")
    ax.set_xlabel("Sample size n (cells counted, log scale)")
    ax.set_ylabel("95 % Wilson CI width  (narrower = more precise)")
    ax.set_title(f"Precision scales with sample size (true WBC fraction = {TRUE_P:.0%})")
    ax.legend()
    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)
    print(f"wrote {out_path}")


def fig_estimate_distribution(out_path: Path, n_trials: int = 5000, seed: int = 7) -> None:
    """Monte Carlo: how far a single sample's estimate can stray from truth.

    WiMi and Haemorasis live on different lattices -- a 100-cell count can only
    land on whole percents -- so they are drawn in stacked panels sharing an
    x-axis. Overlaying them would hide the WiMi mode (which sits exactly on the
    true value) behind the tall, narrow Haemorasis peak.
    """
    rng = np.random.default_rng(seed)
    est_wimi = rng.binomial(N_WIMI, TRUE_P, n_trials) / N_WIMI
    est_hae = rng.binomial(N_HAEMORASIS, TRUE_P, n_trials) / N_HAEMORASIS

    fig, (ax_top, ax_bot) = plt.subplots(2, 1, figsize=(8, 5.5), sharex=True)

    # WiMi: discrete on a 1 % grid -> bins centred on each multiple of 0.01.
    wimi_bins = np.arange(-0.005, est_wimi.max() + 0.015, 0.01)
    ax_top.hist(est_wimi, bins=wimi_bins, color=WIMI_COLOR, alpha=0.85, density=True)
    ax_top.axvline(TRUE_P, color="k", linestyle="--", linewidth=1.5)
    ax_top.set_ylabel("density")
    ax_top.set_title(
        f"WiMi (n={N_WIMI}): sd ~ {est_wimi.std():.3f}  (a single count lands anywhere from 0 % to ~8 %)"
    )

    # Haemorasis: effectively continuous -> fine bins.
    ax_bot.hist(est_hae, bins=40, color=HAE_COLOR, alpha=0.85, density=True)
    ax_bot.axvline(TRUE_P, color="k", linestyle="--", linewidth=1.5,
                   label=f"true p = {TRUE_P:.2f}")
    ax_bot.set_ylabel("density")
    ax_bot.set_xlabel("Estimated WBC fraction from a single sample")
    ax_bot.set_title(
        f"Haemorasis (n={N_HAEMORASIS:,}): sd ~ {est_hae.std():.4f}  (locked onto the truth)"
    )
    ax_bot.legend(loc="upper right")

    fig.suptitle(f"Sampling spread over {n_trials:,} Monte Carlo replications")
    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)
    print(f"wrote {out_path}")


def fig_montage(out_path: Path) -> None:
    """Real rendered smears: sparse Scenario A vs dense Scenario B, same 3 % WBC.

    The only non-statistical figure -- it shows the raw material each observer
    works from. Reuses the actual scenario renderer, so the picture and the
    numbers come from the same code the pipeline uses.
    """
    import generate_synthetic_data as gsd  # type: ignore  # local: pulls in Pillow only here

    img_a, cells_a = gsd.generate_image(N_WIMI, 1024, 1024, seed=42, allow_overlap=False)
    img_b, cells_b = gsd.generate_image(N_HAEMORASIS, 4096, 4096, seed=42, allow_overlap=True)

    fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(11, 5.6))
    for ax, img, cells, who in (
        (ax_a, img_a, cells_a, "Scenario A - WiMi"),
        (ax_b, img_b, cells_b, "Scenario B - Haemorasis"),
    ):
        ax.imshow(np.asarray(img.resize((900, 900))))
        n_wbc = sum(1 for c in cells if c.cell_type == "WBC")
        ax.set_title(f"{who}: {len(cells):,} cells  ({n_wbc} WBC = {n_wbc / len(cells):.1%})",
                     fontsize=12)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.grid(False)
    fig.suptitle("Same 3 % WBC fraction, two sample sizes -- what each observer works from",
                 fontsize=13)
    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)
    print(f"wrote {out_path}")


def fig_reproducibility(out_path: Path, n_pairs: int = 4000, seed: int = 11) -> None:
    """Two independent counts of the *same* patient: do two observers agree?

    Each point is one patient measured twice. Points on the diagonal mean the
    two counts agree; the dotted lines mark a 2x disagreement. WiMi estimates
    live on a 1 % lattice (hence the grid of red points) and scatter far off the
    diagonal; Haemorasis pairs collapse onto it.
    """
    rng = np.random.default_rng(seed)
    w1 = rng.binomial(N_WIMI, TRUE_P, n_pairs) / N_WIMI
    w2 = rng.binomial(N_WIMI, TRUE_P, n_pairs) / N_WIMI
    h1 = rng.binomial(N_HAEMORASIS, TRUE_P, n_pairs) / N_HAEMORASIS
    h2 = rng.binomial(N_HAEMORASIS, TRUE_P, n_pairs) / N_HAEMORASIS

    def _frac_disagree(a: np.ndarray, b: np.ndarray) -> float:
        hi, lo = np.maximum(a, b), np.minimum(a, b)
        return float(np.mean(hi > 2 * lo))  # a zero count vs a non-zero one also disagrees

    lim = float(max(w1.max(), w2.max())) * 1.05
    grid = np.linspace(0, lim, 100)
    fig, ax = plt.subplots(figsize=(7.2, 7.0))
    ax.plot(grid, grid, "k--", linewidth=1, alpha=0.7, label="perfect agreement")
    ax.plot(grid, 2 * grid, "k:", linewidth=1, alpha=0.5)
    ax.plot(grid, 0.5 * grid, "k:", linewidth=1, alpha=0.5, label="2x disagreement")
    ax.scatter(w1, w2, s=14, color=WIMI_COLOR, alpha=0.15, label=f"WiMi pair (n={N_WIMI})")
    ax.scatter(h1, h2, s=14, color=HAE_COLOR, alpha=0.35,
               label=f"Haemorasis pair (n={N_HAEMORASIS:,})")
    ax.set_xlim(0, lim)
    ax.set_ylim(0, lim)
    ax.set_aspect("equal")
    ax.set_xlabel("WBC fraction, observer #1")
    ax.set_ylabel("WBC fraction, observer #2")
    ax.set_title("Reproducibility: two independent counts of the same patient")
    ax.text(0.03, 0.97,
            f"disagree by >2x:\n  WiMi: {_frac_disagree(w1, w2):.0%} of pairs\n"
            f"  Haemorasis: {_frac_disagree(h1, h2):.1%} of pairs",
            transform=ax.transAxes, va="top", fontsize=11,
            bbox=dict(boxstyle="round", fc="white", ec="0.7"))
    ax.legend(loc="lower right", fontsize=9)
    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)
    print(f"wrote {out_path}")


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out", type=Path, default=Path("docs/assets"),
                   help="output directory for committed README figures")
    args = p.parse_args()

    args.out.mkdir(parents=True, exist_ok=True)
    _style()

    fig_montage(args.out / "sample_montage.png")

    comparison = compare_precision(N_WIMI, N_HAEMORASIS, TRUE_P)
    plot_ci_comparison(comparison, args.out / "ci_comparison.png")
    print(f"wrote {args.out / 'ci_comparison.png'}")

    fig_ci_width_vs_n(args.out / "ci_width_vs_n.png")
    fig_estimate_distribution(args.out / "estimate_distribution.png")
    fig_reproducibility(args.out / "reproducibility.png")

    print(f"\nDone. {len(list(args.out.glob('*.png')))} figures in {args.out}/")


if __name__ == "__main__":
    main()
