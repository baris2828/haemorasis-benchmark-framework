"""Tests for the synthetic data generator."""

import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from scripts.generate_synthetic_data import (  # noqa: E402
    WBC_FRACTION,
    generate_image,
    generate_scenario,
)


def test_scenario_a_counts_match_ground_truth(tmp_path):
    generate_scenario("A", tmp_path, n_samples=1)
    json_files = list(tmp_path.glob("*.json"))
    assert len(json_files) == 1
    gt = json.loads(json_files[0].read_text())
    assert gt["scenario"] == "A"
    # Scenario A is non-overlapping so the generator may place fewer than 100
    # cells, but it should always land within ~10% of the target.
    assert 90 <= gt["n_cells"] <= 100
    assert gt["counts"]["RBC"] + gt["counts"]["WBC"] == gt["n_cells"]
    assert gt["counts"]["WBC"] == int(round(gt["n_cells"] * WBC_FRACTION))


def test_generate_image_returns_expected_shape():
    img, cells = generate_image(50, 256, 256, seed=1, allow_overlap=False)
    assert img.size == (256, 256)
    assert 40 <= len(cells) <= 50
    for cell in cells:
        assert 0 <= cell.x < 256
        assert 0 <= cell.y < 256
        assert cell.cell_type in {"RBC", "WBC"}


def test_generate_image_is_deterministic():
    _, cells_a = generate_image(30, 256, 256, seed=42, allow_overlap=True)
    _, cells_b = generate_image(30, 256, 256, seed=42, allow_overlap=True)
    assert [(c.x, c.y, c.cell_type) for c in cells_a] == \
           [(c.x, c.y, c.cell_type) for c in cells_b]


def test_unknown_scenario_raises(tmp_path):
    with pytest.raises(ValueError):
        generate_scenario("Z", tmp_path, n_samples=1)
