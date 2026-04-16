"""Tests for the mocked Haemorasis and WiMi observers."""

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src.haemorasis_mock import HaemorasisMock, HumanReviewerMock  # noqa: E402


def _make_cells(n_rbc: int, n_wbc: int) -> list[dict]:
    return (
        [{"cell_type": "RBC"}] * n_rbc
        + [{"cell_type": "WBC"}] * n_wbc
    )


def test_mock_perfect_when_error_rates_zero():
    mock = HaemorasisMock(miss_rate=0.0, misclass_rate=0.0, seed=0)
    cells = _make_cells(970, 30)
    result = mock.analyse(cells)
    assert result.n_detected == 1000
    assert result.counts["WBC"] == 30
    assert result.wbc_fraction == pytest.approx(0.03)


def test_mock_wbc_fraction_converges_to_truth_large_n():
    mock = HaemorasisMock(miss_rate=0.02, misclass_rate=0.015, seed=123)
    cells = _make_cells(9700, 300)
    result = mock.analyse(cells)
    # With misclass balanced between classes, the estimator is biased by
    # (p * (1-m) + (1-p) * m). For true p=0.03 and m=0.015 that gives 0.0441.
    # So we accept a wide tolerance around that biased target.
    assert 0.03 <= result.wbc_fraction <= 0.06


def test_human_reviewer_subsamples():
    mock = HumanReviewerMock(sample_size=100, seed=0)
    cells = _make_cells(9700, 300)
    result = mock.analyse(cells)
    assert result.n_detected == 100
    total = result.counts["RBC"] + result.counts["WBC"]
    assert total == 100


def test_human_reviewer_handles_small_pool():
    mock = HumanReviewerMock(sample_size=100, seed=0)
    cells = _make_cells(40, 10)
    result = mock.analyse(cells)
    # Pool smaller than sample_size: takes everything available.
    assert result.n_detected == 50


def test_invalid_error_rates():
    with pytest.raises(ValueError):
        HaemorasisMock(miss_rate=1.5)
    with pytest.raises(ValueError):
        HaemorasisMock(misclass_rate=-0.1)
    with pytest.raises(ValueError):
        HumanReviewerMock(sample_size=0)


def test_mock_seed_reproducible():
    cells = _make_cells(100, 10)
    a = HaemorasisMock(seed=7).analyse(cells).to_dict()
    b = HaemorasisMock(seed=7).analyse(cells).to_dict()
    assert a == b
