"""Copy the figures shown in the README from ``results/`` to ``docs/images/``."""

from __future__ import annotations

import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FIGURES = {
    "ppi": (
        "network",
        "hubs",
        "degree_distribution",
        "centrality",
        "communities",
        "modularity",
        "robustness",
        "comparison",
        "evidence",
        "enrichment",
    ),
    "regulatory": ("network",),
    "coexpression": ("coexpression_heatmap", "correlation_distribution", "network"),
}


def main() -> None:
    """Copy every gallery figure."""
    target = ROOT / "docs/images"
    target.mkdir(parents=True, exist_ok=True)
    for analysis, names in FIGURES.items():
        for name in names:
            stem = f"{analysis}_network" if name == "network" else name
            shutil.copyfile(ROOT / f"results/{analysis}/figures/{name}.png", target / f"{stem}.png")


if __name__ == "__main__":
    main()
