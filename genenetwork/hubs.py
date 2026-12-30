"""Candidate hub genes from configurable centrality criteria.

A hub is a statement about a node's position in one particular network. It is a
computational candidate, not evidence of biological importance or essentiality.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from genenetwork.centrality import CentralityResult, parse_metrics
from genenetwork.utils import AnalysisError, ConfigError, rank_descending

HUB_LABEL = "computational network candidate"
DEFAULT_HUB_METRICS = ("degree", "betweenness", "eigenvector")


@dataclass
class HubResult:
    """Ranked genes with the candidate flag."""

    table: pd.DataFrame
    metrics: list[str]
    criterion: str
    notes: list[str] = field(default_factory=list)

    @property
    def candidates(self) -> pd.DataFrame:
        """Rows flagged as hub candidates, best first."""
        return self.table[self.table["hub_candidate"]].reset_index(drop=True)


def identify_hubs(
    centrality: CentralityResult,
    metrics: list[str] | None = None,
    top_n: int | None = 10,
    top_fraction: float | None = None,
    min_degree: int = 2,
) -> HubResult:
    """Rank genes by one or more centralities and flag the top ones.

    For each metric a gene receives a percentile score: the share of the other genes it
    beats, counting ties as one half. The hub score is the unweighted mean of these
    percentiles. A missing value (for example eigenvector centrality outside the largest
    component) scores 0.

    Args:
        centrality: Result of :func:`genenetwork.centrality.centrality_analysis`.
        metrics: Metrics to combine; one name gives a single-metric ranking.
        top_n: Number of candidates. Genes tied with the last one are included.
        top_fraction: Alternative to ``top_n``: fraction of eligible genes.
        min_degree: Genes with fewer neighbours are ranked but never flagged.
    """
    wanted = parse_metrics(metrics or DEFAULT_HUB_METRICS)
    missing = [metric for metric in wanted if metric not in centrality.metrics]
    if missing:
        raise AnalysisError(f"Centrality was not calculated for: {', '.join(missing)}.")
    if "degree" not in centrality.metrics:
        raise AnalysisError("Hub identification needs degree centrality.")
    if (top_n is None) == (top_fraction is None):
        raise ConfigError("Set exactly one of top_n and top_fraction.")
    if top_n is not None and top_n < 1:
        raise ConfigError("top_n must be at least 1.")
    if top_fraction is not None and not 0 < top_fraction <= 1:
        raise ConfigError("top_fraction must be in (0, 1].")

    source = centrality.table
    n = len(source)
    table = source[["gene"]].copy()
    notes: list[str] = []
    percentiles = []
    for metric in wanted:
        values = source[metric]
        table[metric] = values
        rounded = values.map(lambda v: float(f"{v:.12g}") if pd.notna(v) else -np.inf)
        percentile = (rounded.rank(method="average") - 1) / max(n - 1, 1)
        percentile = percentile.where(values.notna(), 0.0)
        table[f"{metric}_percentile"] = percentile
        percentiles.append(percentile)
        if values.isna().any():
            notes.append(f"{int(values.isna().sum())} genes without {metric} centrality scored 0.")
    table["hub_score"] = pd.concat(percentiles, axis=1).mean(axis=1)
    table["hub_rank"] = rank_descending(table["hub_score"]).astype("Int64")
    neighbours = (source["degree"] * max(n - 1, 0)).round()
    eligible = neighbours >= min_degree
    pool = table.loc[eligible, "hub_score"]
    count = min(top_n or max(1, round((top_fraction or 0) * len(pool))), len(pool))
    table["hub_candidate"] = False
    if count:
        cutoff = rank_descending(pool)
        chosen = cutoff[cutoff <= count].index
        table.loc[chosen, "hub_candidate"] = True
        if len(chosen) > count:
            notes.append(f"{len(chosen)} genes are flagged because of ties at position {count}.")
    else:
        notes.append(f"No gene has at least {min_degree} neighbours, so none was flagged.")
    table["label"] = np.where(table["hub_candidate"], HUB_LABEL, "")
    table = table.sort_values(["hub_rank", "gene"], ignore_index=True)
    size = f"top {top_n}" if top_n is not None else f"top {100 * (top_fraction or 0):g}%"
    criterion = f"{size} by mean percentile of {', '.join(wanted)}; at least {min_degree} neighbours"
    return HubResult(table, wanted, criterion, notes)
