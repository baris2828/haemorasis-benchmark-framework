"""Tests for the benchmark runner."""

import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src.benchmark_haemorasis import benchmark_scenario, run  # noqa: E402


def _write_ground_truth(dir_: Path, scenario: str, n_rbc: int, n_wbc: int, idx: int = 0):
    cells = (
        [{"cell_type": "RBC", "x": 0, "y": 0, "radius": 10}] * n_rbc
        + [{"cell_type": "WBC", "x": 0, "y": 0, "radius": 15}] * n_wbc
    )
    gt = {
        "scenario": scenario,
        "seed": 1,
        "image_size": [256, 256],
        "n_cells": n_rbc + n_wbc,
        "counts": {"RBC": n_rbc, "WBC": n_wbc},
        "cells": cells,
    }
    dir_.mkdir(parents=True, exist_ok=True)
    (dir_ / f"sample_{idx:03d}.json").write_text(json.dumps(gt))


def test_benchmark_scenario_produces_metrics(tmp_path):
    _write_ground_truth(tmp_path, "A", 97, 3)
    rows = benchmark_scenario(tmp_path, "wimi", seed=0)
    assert len(rows) == 1
    r = rows[0]
    assert set(r).issuperset({
        "n_gt", "n_observed", "count_relative_error",
        "gt_wbc_fraction", "observed_wbc_fraction",
        "wbc_fraction_abs_error", "observer", "scenario",
    })
    assert r["observer"] == "wimi"


def test_run_writes_both_scenarios(tmp_path):
    _write_ground_truth(tmp_path / "scenario_a", "A", 97, 3)
    _write_ground_truth(tmp_path / "scenario_b", "B", 9700, 300)
    out = tmp_path / "results.json"
    results = run(tmp_path, out)
    assert out.exists()
    data = json.loads(out.read_text())
    assert "scenario_a" in data
    assert "scenario_b" in data
    assert data["scenario_a"]["observer"] == "wimi"
    assert data["scenario_b"]["observer"] == "haemorasis"
    assert results == data


def test_benchmark_unknown_observer_raises(tmp_path):
    _write_ground_truth(tmp_path, "A", 10, 1)
    with pytest.raises(ValueError):
        benchmark_scenario(tmp_path, "not_a_real_observer")
