"""Benchmark Haemorasis (mocked) against synthetic ground-truth data.

Produces two kinds of numbers:

  * **Counting accuracy** -- how close the reported detected-cell count is
    to ground truth, especially on 10,000+ cell samples where tracking
    every cell by hand is impossible.
  * **Characterisation accuracy** -- absolute error on the WBC fraction
    (the clinically meaningful ratio).

The script writes a JSON summary to ``evaluations/benchmark_results.json``
and prints a compact per-scenario table to stdout.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

from src.haemorasis_mock import HaemorasisMock, HumanReviewerMock


def load_ground_truth(data_dir: Path) -> list[dict[str, Any]]:
    samples = []
    for json_path in sorted(data_dir.glob("*.json")):
        with open(json_path) as f:
            samples.append(json.load(f))
    return samples


def _per_sample_metrics(gt: dict[str, Any], observed: dict[str, Any]) -> dict[str, float]:
    n_gt = gt["n_cells"]
    gt_wbc_frac = gt["counts"]["WBC"] / n_gt if n_gt else 0.0
    obs_n = observed["n_detected"] or 1
    count_err = abs(observed["n_detected"] - n_gt) / n_gt if n_gt else 0.0
    return {
        "n_gt": n_gt,
        "n_observed": observed["n_detected"],
        "count_relative_error": count_err,
        "gt_wbc_fraction": gt_wbc_frac,
        "observed_wbc_fraction": observed["wbc_fraction"],
        "wbc_fraction_abs_error": abs(gt_wbc_frac - observed["wbc_fraction"]),
    }


def benchmark_scenario(
    data_dir: Path,
    observer_name: str,
    seed: int = 123,
) -> list[dict[str, float]]:
    if observer_name == "haemorasis":
        observer: Any = HaemorasisMock(seed=seed)
    elif observer_name == "wimi":
        observer = HumanReviewerMock(seed=seed)
    else:
        raise ValueError(f"Unknown observer: {observer_name}")

    results = []
    for gt in load_ground_truth(data_dir):
        out = observer.analyse(gt["cells"]).to_dict()
        metrics = _per_sample_metrics(gt, out)
        metrics["observer"] = observer_name
        metrics["scenario"] = gt["scenario"]
        results.append(metrics)
    return results


def _scenario_summary(rows: list[dict[str, Any]]) -> dict[str, float]:
    if not rows:
        return {}
    count_err = sum(r["count_relative_error"] for r in rows) / len(rows)
    wbc_err = sum(r["wbc_fraction_abs_error"] for r in rows) / len(rows)
    return {
        "n_samples": len(rows),
        "mean_count_relative_error": count_err,
        "mean_wbc_fraction_abs_error": wbc_err,
    }


def run(data_root: Path, out_path: Path, seed: int = 123) -> dict[str, Any]:
    all_results: dict[str, Any] = {}
    for scenario, observer in (("scenario_a", "wimi"), ("scenario_b", "haemorasis")):
        scenario_dir = data_root / scenario
        if not scenario_dir.exists():
            continue
        rows = benchmark_scenario(scenario_dir, observer, seed=seed)
        all_results[scenario] = {
            "observer": observer,
            "per_sample": rows,
            "summary": _scenario_summary(rows),
        }

    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w") as f:
        json.dump(all_results, f, indent=2)

    for scenario, block in all_results.items():
        s = block["summary"]
        if not s:
            continue
        print(
            f"{scenario:<12} observer={block['observer']:<10} "
            f"n={s['n_samples']:<3} "
            f"count_err={s['mean_count_relative_error']:.4f} "
            f"wbc_err={s['mean_wbc_fraction_abs_error']:.4f}"
        )
    return all_results


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=Path("data"))
    p.add_argument("--out", type=Path,
                   default=Path("evaluations/benchmark_results.json"))
    p.add_argument("--seed", type=int, default=123)
    args = p.parse_args()
    run(args.data, args.out, seed=args.seed)


if __name__ == "__main__":
    main()
