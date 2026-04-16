# Methodology

## Why the evaluation target is a *statistic*, not a cell

The clinical output of a blood-cell differential is a proportion — the
fraction of WBCs, or of a WBC sub-type — not a verdict on any individual
cell. Whoever produces that proportion (human or machine) is estimating a
population parameter from a finite sample. The precision of the estimate
depends on three things:

1. Sampling distribution (Bernoulli for each cell under a fixed true p).
2. Sample size `n` (independent draws).
3. Per-observation bias (miss rate, misclassification).

Components (1) and (2) give a `1/√n` precision curve. Component (3) shifts
the point estimate but does not narrow the interval. That is why the
evaluation focuses on sample size: it is the axis where a human observer
cannot compete.

## Modelling assumptions

Per-cell errors are modelled as independent Bernoulli draws — one for
missing a cell, one for swapping its class label. Both the
`HaemorasisMock` and the `HumanReviewerMock` are therefore *unbiased*
estimators of the true WBC fraction (except for the tiny asymmetric bias
introduced by misclassification when `p ≠ 0.5`, which we accept as noise
at the scales we care about). This is deliberate: if the mock were biased,
you would not know whether precision gaps came from bias or from sample
size. Making the mock unbiased isolates the sample-size effect.

In the real pipeline, segmentation error is spatially correlated — missed
cells cluster in dense regions and correlated overlaps. The current mock
does not capture this. An extension would replace the Bernoulli draw with
a Poisson-cluster detection model and a covariance matrix on
misclassification. That change does not affect the central argument; it
only changes the *effective* `n`.

## Inference: Wilson score interval

For a binomial proportion, the Wilson score interval
(`src/statistical_comparison.py::wilson_ci`) is a better default than
the classical normal approximation near the boundary — important here
because `p = 0.03` is close to 0. The interval for `k` successes out of
`n` at confidence `1 − α`:

```
z  = Φ⁻¹(1 − α/2)
p̂ = k / n
Δ  = z · √(p̂(1 − p̂)/n + z²/(4n²)) / (1 + z²/n)
lo = (p̂ + z²/(2n))/(1 + z²/n) − Δ
hi = (p̂ + z²/(2n))/(1 + z²/n) + Δ
```

At `n = 100, k = 3`: CI ≈ [0.0104, 0.0850] → width ≈ 0.075.
At `n = 10 000, k = 300`: CI ≈ [0.0269, 0.0335] → width ≈ 0.0066.
Ratio ≈ 11.3. The `√100 = 10` rule of thumb holds.

## Monte Carlo cross-check

Even at fixed true `p`, the observed `k` is random, so the CI width is
itself a random variable. The `monte_carlo_coverage` function draws
2 000 Bernoulli(`n`, `p`) samples for each observer and reports mean CI
widths and the standard deviation of the point estimate. This confirms
the analytical ratio is not a one-shot artefact.

## Interpretation

A CI width of ~0.075 at `n = 100` means two WiMis applying the same
protocol to the same patient can legitimately disagree by a *factor of
several* on the reported WBC fraction. That defeats the purpose of a
quantitative differential. A CI width of ~0.0066 at `n = 10 000`
resolves clinically relevant shifts.

This is the core result. Everything else in the framework — synthetic
data, mock observers, benchmark tables — exists to make this result
reproducible and to leave room for more realistic error models later.
