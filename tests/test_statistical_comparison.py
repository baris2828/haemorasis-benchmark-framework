"""Tests for the statistical comparison module."""

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src.statistical_comparison import (  # noqa: E402
    compare_precision,
    monte_carlo_coverage,
    wilson_ci,
)


def test_wilson_ci_contains_phat():
    lo, hi = wilson_ci(30, 1000)
    assert lo < 0.03 < hi


def test_wilson_ci_width_shrinks_with_n():
    narrow = wilson_ci(300, 10_000)
    wide = wilson_ci(3, 100)
    assert (wide[1] - wide[0]) > (narrow[1] - narrow[0])


def test_wilson_ci_degenerate():
    # k = 0: lower bound should be at 0 (within float tolerance).
    lo, hi = wilson_ci(0, 100)
    assert lo == pytest.approx(0.0, abs=1e-12)
    assert 0 < hi < 0.1
    # n = 0 fallback
    assert wilson_ci(0, 0) == (0.0, 0.0)


def test_compare_precision_reports_wider_wimi_ci():
    comp = compare_precision(100, 10_000, 0.03)
    assert comp["wimi"]["ci_width"] > comp["haemorasis"]["ci_width"]
    # With n=100 vs n=10,000, CI width ratio should be roughly sqrt(100)=10.
    assert 5 < comp["precision_ratio_wimi_to_haemorasis"] < 20


def test_monte_carlo_haemorasis_sd_much_smaller():
    mc = monte_carlo_coverage(true_p=0.03, n_wimi=100,
                              n_haemorasis=10_000, n_trials=300, seed=11)
    # sd of estimate should be ~sqrt(p(1-p)/n), about 10x smaller for n=10k
    assert mc["wimi"]["sd_estimate"] > 3 * mc["haemorasis"]["sd_estimate"]
