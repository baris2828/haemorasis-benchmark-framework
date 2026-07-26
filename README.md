# Haemorasis Reliability Evaluation

An evaluation framework for **Haemorasis**, a high-throughput AI pipeline for
blood-cell analysis in microscopy images (DKFZ / Cambridge Stem Cell Institute,
*Nature Communications*, 2023).

This repository asks a very specific question:

> Can Haemorasis reliably replace a human scientific assistant (WiMi) on
> blood-cell differential counts — not by being more accurate per cell,
> but by analysing **10,000+ cells per sample** instead of the ~100 cells a
> human can realistically tally by hand?

The answer matters because a differential count is a *population statistic*:
the thing clinicians actually use is the WBC fraction (or sub-type
prevalence), and the precision of that statistic scales with `1/√n`.

> **German version:** see [README.de.md](README.de.md).

## Methodology at a glance

1. **Synthetic data** — two scenarios:
   * Scenario A: 100 non-overlapping cells (what a WiMi would see).
   * Scenario B: 10,000 densely packed cells (what Haemorasis ingests).

   The true WBC fraction is fixed at 3 %. Every image ships with a JSON
   ground-truth file listing every cell.

2. **Mock observers** — both modelled as *unbiased* Bernoulli estimators
   so any precision gap the framework reports comes purely from sample size.
   * `HaemorasisMock`: small per-cell miss and misclassification rates,
     sees every cell.
   * `HumanReviewerMock`: very accurate per cell, limited to 100 cells.

3. **Benchmark** — measures counting error and WBC-fraction error per
   scenario, writes `evaluations/benchmark_results.json`.

4. **Statistical comparison** — Wilson 95 % CIs for both sample sizes,
   plus a 2 000-trial Monte Carlo study. The CI width ratio (~10×) is the
   main headline; see the [Results](#results) figures below.

5. **Reliability report** — `docs/reliability_report.md` is assembled from
   the benchmark and stats artefacts by `run_eval.py`.

## Results

The whole argument in five pictures (all reproducible — see below).

**What each observer works from.** Both smears carry the same 3 % WBC fraction.
The WiMi hand-counts ~100 well-separated cells; Haemorasis ingests 10,000 densely
packed ones — the WBCs (purple/blue) are the rare events being estimated.

![Synthetic smears: 100 sparse cells vs 10,000 packed cells, both at 3 % WBC](docs/assets/sample_montage.png)

**A single 100-cell count can land almost anywhere; a 10,000-cell count cannot.**
The 95 % Wilson CI on the WBC fraction is roughly **10× wider** for the WiMi.

![95 % Wilson confidence interval: WiMi (n=100) vs Haemorasis (n=10,000)](docs/assets/ci_comparison.png)

**Precision scales like 1/√n.** Counting 100× more cells buys ~10× tighter
intervals — the WiMi and Haemorasis operating points are marked.

![95 % CI width as a function of sample size](docs/assets/ci_width_vs_n.png)

**What that means for a single sample.** Over 5,000 Monte Carlo replications
(panels share the x-axis). A 100-cell count can only land on whole percents
and is smeared across the entire clinically relevant range; the 10,000-cell
estimate collapses onto the true value.

![Monte Carlo sampling spread of the WBC-fraction estimate](docs/assets/estimate_distribution.png)

**And what it means for agreement between two observers.** Count the same patient
twice: two WiMis disagree by more than 2× in **36 % of cases**, while two
Haemorasis runs effectively never do. Points on the diagonal agree; the red
1 %-lattice scatters far off it.

![Reproducibility: two independent counts of the same patient](docs/assets/reproducibility.png)

Regenerate the figures after changing the model:

```bash
python scripts/make_readme_figures.py       # writes docs/assets/*.png
```

## Quickstart

```bash
python -m venv .venv
source .venv/bin/activate          # or .venv\Scripts\activate on Windows
pip install -r requirements.txt

# End-to-end pipeline (generates data, benchmarks, stats, report).
# Use --fast for a quick smoke run.
python run_eval.py --fast

# Individual steps
python scripts/generate_synthetic_data.py --samples 2
python -m src.benchmark_haemorasis
python -m src.statistical_comparison
```

Tests:

```bash
pytest
```

## Repository layout

```
.
├── run_eval.py                        # end-to-end pipeline
├── scripts/
│   ├── generate_synthetic_data.py     # scenario A + B image generator
│   └── make_readme_figures.py         # committed README figures -> docs/assets/
├── src/
│   ├── haemorasis_mock.py             # mocked observers
│   ├── benchmark_haemorasis.py        # per-sample benchmark
│   └── statistical_comparison.py      # Wilson CIs + Monte Carlo
├── tests/                             # pytest unit tests
├── data/                              # generated images + ground truth
├── evaluations/                       # benchmark + stats output
├── docs/
│   ├── assets/                        # committed README figures (*.png)
│   ├── methodology.md
│   └── reliability_report.md          # assembled from pipeline output
├── requirements.txt
├── LICENSE
└── .gitignore
```

## Why this evaluation framing

Per-cell accuracy is a distraction. A WiMi with a microscope is already
>99 % accurate per cell — you cannot beat them by being more careful.
You beat them by looking at 100× more cells. The whole purpose of this
framework is to quantify that statistical gap and make the trade-off
legible in a report a clinician or reviewer can actually use.

The headline experiment — Wilson CI on the WBC fraction at n = 100 vs
n = 10,000 — is trivially reproducible and the factor-of-ten gap is the
argument.

## Limitations

* Haemorasis itself is **mocked** in this repo; the real model binary is
  not distributed. The mock is a Bernoulli-error model, which is
  intentionally idealised — real segmentation error is spatially
  correlated (missed cells cluster in dense regions). A real evaluation
  would instrument the real pipeline and replace `HaemorasisMock`.
* The synthetic images are cartoon-like; they exist mainly to give the
  ground-truth JSON a visual anchor.
* WBC fraction is the only statistic reported. Extending to cell
  sub-types is straightforward and left as follow-up work.

## License

MIT — see [LICENSE](LICENSE).
