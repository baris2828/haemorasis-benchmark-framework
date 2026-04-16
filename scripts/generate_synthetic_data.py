"""Synthetic blood smear microscopy image generator for Haemorasis evaluation.

Two scenarios are produced:
  * Scenario A -- WiMi (human reviewer) sample: 100 well-separated cells.
  * Scenario B -- Haemorasis high-throughput sample: 10,000+ densely packed cells.

Each rendered PNG is accompanied by a JSON file containing the ground truth
(cell positions, radii, and cell types). The ground truth is what downstream
benchmark and statistical-comparison scripts read; the images themselves are
primarily illustrative and are not re-analysed in the mock pipeline.
"""

from __future__ import annotations

import argparse
import json
import random
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFilter

# WBC differential fraction used as the "true" proportion in our simulated
# samples. Real peripheral blood has far fewer WBCs, but 3 % keeps the
# statistical-power comparison meaningful at both sample sizes.
WBC_FRACTION = 0.03

RBC_RADIUS_RANGE = (8, 12)
WBC_RADIUS_SCALE = 1.5


@dataclass
class Cell:
    x: int
    y: int
    radius: int
    cell_type: str  # "RBC" or "WBC"


def _render_cell(draw: ImageDraw.ImageDraw, cell: Cell, rng: random.Random) -> None:
    if cell.cell_type == "RBC":
        base = (
            200 + rng.randint(-10, 10),
            90 + rng.randint(-10, 10),
            100 + rng.randint(-10, 10),
        )
        draw.ellipse(
            (cell.x - cell.radius, cell.y - cell.radius,
             cell.x + cell.radius, cell.y + cell.radius),
            fill=base,
            outline=(150, 50, 70),
        )
        inner = cell.radius // 2
        draw.ellipse(
            (cell.x - inner, cell.y - inner, cell.x + inner, cell.y + inner),
            fill=(230, 150, 160),
        )
    else:  # WBC
        draw.ellipse(
            (cell.x - cell.radius, cell.y - cell.radius,
             cell.x + cell.radius, cell.y + cell.radius),
            fill=(180, 170, 210),
            outline=(100, 90, 140),
        )
        inner = int(cell.radius * 0.65)
        draw.ellipse(
            (cell.x - inner, cell.y - inner, cell.x + inner, cell.y + inner),
            fill=(90, 60, 150),
        )


def _sample_positions(
    n: int,
    width: int,
    height: int,
    radius_range: tuple[int, int],
    rng: random.Random,
    allow_overlap: bool,
) -> list[Cell]:
    cells: list[Cell] = []
    attempts = 0
    max_attempts = n * 80
    min_r, max_r = radius_range
    while len(cells) < n and attempts < max_attempts:
        attempts += 1
        radius = rng.randint(min_r, max_r)
        x = rng.randint(radius, width - radius)
        y = rng.randint(radius, height - radius)
        if not allow_overlap:
            collision = False
            for c in cells:
                dx, dy = c.x - x, c.y - y
                if (dx * dx + dy * dy) ** 0.5 < (c.radius + radius + 2):
                    collision = True
                    break
            if collision:
                continue
        cells.append(Cell(x=x, y=y, radius=radius, cell_type="RBC"))
    if len(cells) < n:
        print(f"  warning: only placed {len(cells)}/{n} cells within attempt budget")
    return cells


def generate_image(
    n_cells: int,
    width: int,
    height: int,
    seed: int,
    allow_overlap: bool,
) -> tuple[Image.Image, list[Cell]]:
    rng = random.Random(seed)
    np_rng = np.random.default_rng(seed)

    bg = np.full((height, width, 3), (245, 225, 230), dtype=np.uint8)
    noise = np_rng.normal(0, 5, bg.shape)
    bg = np.clip(bg.astype(np.float32) + noise, 0, 255).astype(np.uint8)
    img = Image.fromarray(bg)
    draw = ImageDraw.Draw(img)

    cells = _sample_positions(n_cells, width, height, RBC_RADIUS_RANGE, rng, allow_overlap)

    n_wbc = int(round(len(cells) * WBC_FRACTION))
    wbc_indices = set(rng.sample(range(len(cells)), n_wbc))
    for i, c in enumerate(cells):
        if i in wbc_indices:
            c.cell_type = "WBC"
            c.radius = int(c.radius * WBC_RADIUS_SCALE)

    rng.shuffle(cells)
    for c in cells:
        _render_cell(draw, c, rng)

    return img.filter(ImageFilter.GaussianBlur(radius=0.5)), cells


def generate_scenario(
    scenario: str,
    out_dir: Path,
    n_samples: int,
    seed_base: int = 42,
) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    if scenario == "A":
        n_cells, width, height, allow_overlap = 100, 1024, 1024, False
    elif scenario == "B":
        n_cells, width, height, allow_overlap = 10_000, 4096, 4096, True
    else:
        raise ValueError(f"Unknown scenario: {scenario}")

    for i in range(n_samples):
        seed = seed_base + i
        print(f"[scenario {scenario}] sample {i}: n={n_cells} on {width}x{height}")
        img, cells = generate_image(n_cells, width, height, seed, allow_overlap)
        img.save(out_dir / f"sample_{i:03d}.png")
        gt = {
            "scenario": scenario,
            "seed": seed,
            "image_size": [width, height],
            "n_cells": len(cells),
            "counts": {
                "RBC": sum(1 for c in cells if c.cell_type == "RBC"),
                "WBC": sum(1 for c in cells if c.cell_type == "WBC"),
            },
            "cells": [asdict(c) for c in cells],
        }
        with open(out_dir / f"sample_{i:03d}.json", "w") as f:
            json.dump(gt, f)


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=Path("data"),
                   help="output root directory")
    p.add_argument("--samples", type=int, default=2,
                   help="number of samples per scenario")
    p.add_argument("--scenarios", nargs="+", default=["A", "B"],
                   help="which scenarios to generate (A, B)")
    args = p.parse_args()

    for scenario in args.scenarios:
        out_dir = args.out / f"scenario_{scenario.lower()}"
        generate_scenario(scenario, out_dir, args.samples)
    print("Done.")


if __name__ == "__main__":
    main()
