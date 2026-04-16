"""Mock implementation of the Haemorasis cell-analysis system.

The real system (DKFZ / Cambridge Stem Cell Institute, Nature Comms 2023)
segments and characterises blood cells in microscopy images. Here we model
its *statistical* behaviour on pre-labelled ground-truth cells so the
evaluation framework can be exercised without the real model binary.

Two observers are modelled:

* ``HaemorasisMock`` -- high-throughput automated pipeline. It sees every
  cell in the image but has a small per-cell detection miss rate and a
  small per-cell misclassification rate.
* ``HumanReviewerMock`` (WiMi) -- a human scientific assistant. Very
  accurate on the cells they inspect, but physically limited to a small
  subsample (typically ~100 cells).

Per-cell error rates are modelled as independent Bernoulli draws. That is
deliberate: it means both observers are *unbiased* estimators of the true
WBC fraction, so any precision gap we measure comes purely from sample
size -- which is exactly the scientific argument the evaluation tests.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np


@dataclass
class AnalysisResult:
    n_detected: int
    counts: dict[str, int]
    wbc_fraction: float

    def to_dict(self) -> dict[str, Any]:
        return {
            "n_detected": self.n_detected,
            "counts": dict(self.counts),
            "wbc_fraction": self.wbc_fraction,
        }


def _fraction(counts: dict[str, int], key: str) -> float:
    total = sum(counts.values())
    return counts.get(key, 0) / total if total else 0.0


class HaemorasisMock:
    """High-throughput automated analysis with Bernoulli per-cell errors."""

    def __init__(
        self,
        miss_rate: float = 0.02,
        misclass_rate: float = 0.015,
        seed: int | None = 0,
    ) -> None:
        if not 0 <= miss_rate < 1:
            raise ValueError("miss_rate must be in [0, 1)")
        if not 0 <= misclass_rate < 1:
            raise ValueError("misclass_rate must be in [0, 1)")
        self.miss_rate = miss_rate
        self.misclass_rate = misclass_rate
        self._rng = np.random.default_rng(seed)

    def analyse(self, ground_truth_cells: list[dict[str, Any]]) -> AnalysisResult:
        counts = {"RBC": 0, "WBC": 0}
        n_detected = 0
        for cell in ground_truth_cells:
            if self._rng.random() < self.miss_rate:
                continue
            observed = cell["cell_type"]
            if self._rng.random() < self.misclass_rate:
                observed = "WBC" if observed == "RBC" else "RBC"
            counts[observed] = counts.get(observed, 0) + 1
            n_detected += 1
        return AnalysisResult(
            n_detected=n_detected,
            counts=counts,
            wbc_fraction=_fraction(counts, "WBC"),
        )


class HumanReviewerMock:
    """WiMi / manual differential count on a random subsample."""

    def __init__(
        self,
        sample_size: int = 100,
        misclass_rate: float = 0.005,
        seed: int | None = 0,
    ) -> None:
        if sample_size <= 0:
            raise ValueError("sample_size must be > 0")
        self.sample_size = sample_size
        self.misclass_rate = misclass_rate
        self._rng = np.random.default_rng(seed)

    def analyse(self, ground_truth_cells: list[dict[str, Any]]) -> AnalysisResult:
        pool_size = len(ground_truth_cells)
        take = min(self.sample_size, pool_size)
        idx = self._rng.choice(pool_size, size=take, replace=False)
        counts = {"RBC": 0, "WBC": 0}
        for i in idx:
            t = ground_truth_cells[int(i)]["cell_type"]
            if self._rng.random() < self.misclass_rate:
                t = "WBC" if t == "RBC" else "RBC"
            counts[t] = counts.get(t, 0) + 1
        return AnalysisResult(
            n_detected=take,
            counts=counts,
            wbc_fraction=_fraction(counts, "WBC"),
        )
