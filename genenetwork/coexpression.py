"""Gene co-expression networks.

The edges are statistical associations between expression profiles. They do not show
physical binding, regulation or its direction.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from genenetwork.network_builder import BiologicalNetwork, BuildConfig, build_network
from genenetwork.parser import CANONICAL_COLUMNS, ExpressionMatrix, InteractionTable, Issue
from genenetwork.utils import AnalysisError, ConfigError

METHODS = ("pearson", "spearman", "partial")
CORRECTIONS = ("bh", "by", "holm", "bonferroni", "none")
SIGNS = ("both", "positive", "negative")
MISSING_POLICIES = ("pairwise", "drop_genes", "error")


@dataclass
class CoexpressionConfig:
    """Parameters of the co-expression analysis."""

    method: str = "pearson"
    threshold: float = 0.7
    alpha: float = 0.05
    correction: str = "bh"
    sign: str = "both"
    missing: str = "pairwise"
    min_samples: int = 5
    top_variable: int | None = None
    max_genes: int = 5000

    def validate(self) -> None:
        """Raise :class:`ConfigError` for invalid values."""
        for name, allowed in (
            ("method", METHODS), ("correction", CORRECTIONS), ("sign", SIGNS),
            ("missing", MISSING_POLICIES),
        ):  # fmt: skip
            if getattr(self, name) not in allowed:
                raise ConfigError(
                    f"Co-expression {name} must be one of {', '.join(allowed)}; got {getattr(self, name)!r}."
                )
        if not 0 <= self.threshold <= 1:
            raise ConfigError("The correlation threshold must be between 0 and 1.")
        if not 0 < self.alpha <= 1:
            raise ConfigError("alpha must be in (0, 1].")
        if self.min_samples < 4:
            raise ConfigError("min_samples must be at least 4.")
        if self.top_variable is not None and self.top_variable < 2:
            raise ConfigError("top_variable must be at least 2.")


@dataclass
class CoexpressionResult:
    """Correlations, adjusted p-values and the significant associations."""

    config: CoexpressionConfig
    genes: list[str]
    samples: int
    correlation: pd.DataFrame
    significant: pd.DataFrame
    all_correlations: np.ndarray
    pairs_tested: int
    pairs_untestable: int
    excluded: dict[str, str]
    notes: list[str] = field(default_factory=list)
    source: ExpressionMatrix | None = None

    def summary(self) -> dict[str, Any]:
        """Return headline counts."""
        r = self.significant["correlation"]
        return {
            "method": self.config.method,
            "genes_used": len(self.genes),
            "genes_excluded": len(self.excluded),
            "samples": self.samples,
            "pairs_tested": self.pairs_tested,
            "pairs_untestable": self.pairs_untestable,
            "threshold": self.config.threshold,
            "alpha": self.config.alpha,
            "correction": self.config.correction,
            "significant_associations": len(r),
            "positive_associations": int((r > 0).sum()),
            "negative_associations": int((r < 0).sum()),
        }


def adjust_pvalues(pvalues: np.ndarray, method: str = "bh") -> np.ndarray:
    """Adjust p-values for multiple testing.

    ``bh`` (Benjamini-Hochberg) and ``by`` (Benjamini-Yekutieli) control the false
    discovery rate; ``holm`` and ``bonferroni`` control the family-wise error rate.
    """
    p = np.asarray(pvalues, dtype=float)
    if method not in CORRECTIONS:
        raise ConfigError(f"Unknown correction {method!r}.")
    if p.size and (np.isnan(p).any() or p.min() < 0 or p.max() > 1):
        raise AnalysisError("p-values must be between 0 and 1.")
    m = p.size
    if m == 0 or method == "none":
        return p.copy()
    if method == "bonferroni":
        return np.asarray(np.minimum(p * m, 1.0))
    order = np.argsort(p, kind="stable")
    ranks = np.arange(1, m + 1)
    if method == "holm":
        adjusted = np.maximum.accumulate(p[order] * (m - ranks + 1))
    else:
        scale = float((1.0 / ranks).sum()) if method == "by" else 1.0
        adjusted = np.minimum.accumulate((p[order] * m * scale / ranks)[::-1])[::-1]
    result = np.empty(m)
    result[order] = np.minimum(adjusted, 1.0)
    return result


def correlation_pvalues(r: np.ndarray, n: np.ndarray, controls: int = 0) -> np.ndarray:
    """Two-sided p-values from ``t = r sqrt(df / (1 - r^2))`` with ``df = n - 2 - controls``."""
    df = np.asarray(n, dtype=float) - 2 - controls
    with np.errstate(divide="ignore", invalid="ignore"):
        t = np.abs(r) * np.sqrt(df / np.clip(1.0 - r**2, 0.0, None))
    return np.asarray(2.0 * stats.t.sf(t, df))


def _standardise(block: np.ndarray, rank: bool) -> np.ndarray:
    """Centre rows and scale them to unit length; constant rows become NaN."""
    data = stats.rankdata(block, axis=1) if rank else block
    centred = data - data.mean(axis=1, keepdims=True)
    norm = np.sqrt((centred**2).sum(axis=1, keepdims=True))
    scale = np.abs(data).max(axis=1, keepdims=True, initial=0.0) * math.sqrt(data.shape[1])
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.asarray(np.where(norm > 1e-12 * np.maximum(scale, 1e-300), centred / norm, np.nan))


def correlate(values: np.ndarray, rank: bool, min_samples: int) -> tuple[np.ndarray, np.ndarray]:
    """Return the correlation matrix and the number of shared samples per pair.

    Genes are grouped by their pattern of missing samples. Each pair of groups is
    correlated on the samples present in both, so Spearman ranks are recomputed on
    exactly the shared samples.
    """
    p = values.shape[0]
    r = np.full((p, p), np.nan)
    counts = np.zeros((p, p), dtype=np.int64)
    present = ~np.isnan(values)
    patterns: dict[bytes, list[int]] = {}
    for i in range(p):
        patterns.setdefault(present[i].tobytes(), []).append(i)
    groups = [np.array(members) for members in patterns.values()]
    for a, first in enumerate(groups):
        for second in groups[a:]:
            shared = present[first[0]] & present[second[0]]
            n = int(shared.sum())
            counts[np.ix_(first, second)] = n
            counts[np.ix_(second, first)] = n
            if n < min_samples:
                continue
            x = _standardise(values[np.ix_(first, np.flatnonzero(shared))], rank)
            y = _standardise(values[np.ix_(second, np.flatnonzero(shared))], rank)
            block = np.clip(x @ y.T, -1.0, 1.0)
            r[np.ix_(first, second)] = block
            r[np.ix_(second, first)] = block.T
    return r, counts


def partial_correlation(values: np.ndarray) -> np.ndarray:
    """Correlation of each gene pair controlling for all other genes.

    Uses the inverse correlation matrix, which needs clearly more samples than genes.
    """
    p, n = values.shape
    if n < p + 3:
        raise AnalysisError(
            f"Partial correlation needs at least {p + 3} samples for {p} genes (found {n}). "
            "Reduce the genes (top_variable) or use Pearson or Spearman correlation."
        )
    matrix = np.corrcoef(values)
    if np.linalg.cond(matrix) > 1e10:
        raise AnalysisError(
            "Partial correlation is not defined: some genes are linear combinations of others."
        )
    precision = np.linalg.inv(matrix)
    scale = np.sqrt(np.diag(precision))
    result = -precision / np.outer(scale, scale)
    np.fill_diagonal(result, 1.0)
    return np.asarray(np.clip(result, -1.0, 1.0))


def _select_genes(
    frame: pd.DataFrame, config: CoexpressionConfig, notes: list[str]
) -> tuple[pd.DataFrame, dict[str, str]]:
    excluded: dict[str, str] = {}
    observed = frame.notna().sum(axis=1)
    if config.missing == "error" and frame.isna().any(axis=None):
        raise AnalysisError(
            f"{int((observed < frame.shape[1]).sum())} genes have missing values and the "
            "missing-value policy is 'error'."
        )
    drop = config.missing == "drop_genes" or config.method == "partial"
    for gene in frame.index:
        row = frame.loc[gene].dropna().to_numpy(dtype=float)
        if drop and len(row) < frame.shape[1]:
            excluded[str(gene)] = "missing values"
        elif len(row) < config.min_samples:
            excluded[str(gene)] = f"fewer than {config.min_samples} observed samples"
        elif np.isnan(_standardise(row[None, :], False)).any():
            excluded[str(gene)] = "constant expression"
    kept = frame.drop(index=list(excluded))
    if config.top_variable is not None and len(kept) > config.top_variable:
        order = kept.var(axis=1, ddof=1).sort_values(ascending=False, kind="stable").index
        chosen = set(order[: config.top_variable])
        for gene in kept.index:
            if gene not in chosen:
                excluded[str(gene)] = f"not among the {config.top_variable} most variable genes"
        kept = kept.loc[[gene for gene in kept.index if gene in chosen]]
        notes.append(
            f"Only the {config.top_variable} most variable genes were tested. The filter ignores "
            "correlations, but results depend on this choice."
        )
    return kept, excluded


def coexpression_analysis(
    matrix: ExpressionMatrix, config: CoexpressionConfig | None = None
) -> CoexpressionResult:
    """Test all gene pairs and keep associations that pass both criteria.

    An association is kept when ``|r| >= threshold`` and the adjusted p-value is at most
    ``alpha``. The correction covers every pair tested, not only pairs above the threshold.
    """
    config = config or CoexpressionConfig()
    config.validate()
    frame = matrix.values.sort_index()
    samples = frame.shape[1]
    if samples < config.min_samples:
        raise AnalysisError(f"{samples} samples are too few; at least {config.min_samples} are required.")
    notes = [issue.message for issue in matrix.issues]
    if samples < 15:
        notes.append(
            f"Only {samples} samples: correlations are imprecise and p-values approximate. "
            "Treat this network as exploratory."
        )
    kept, excluded = _select_genes(frame, config, notes)
    p = len(kept)
    if p < 2:
        raise AnalysisError("Fewer than two genes can be analysed after quality checks.")
    if p > config.max_genes:
        raise AnalysisError(
            f"{p} genes give {p * (p - 1) // 2:,} tests, above the max_genes limit of "
            f"{config.max_genes}. Use top_variable to select genes, or raise max_genes if "
            "memory allows (about 40 bytes per pair)."
        )
    values = kept.to_numpy(dtype=float)
    controls = 0
    if config.method == "partial":
        r = partial_correlation(values)
        counts = np.full((p, p), samples)
        controls = p - 2
        notes.append(f"Partial correlations control for the other {controls} genes linearly.")
    else:
        r, counts = correlate(values, config.method == "spearman", config.min_samples)
    if config.method == "spearman" and samples < 10:
        notes.append("Spearman p-values use a t approximation that is rough below 10 samples.")
    rows, cols = np.triu_indices(p, k=1)
    pair_r, pair_n = r[rows, cols], counts[rows, cols]
    testable = ~np.isnan(pair_r)
    rows, cols, pair_r, pair_n = rows[testable], cols[testable], pair_r[testable], pair_n[testable]
    pvalues = correlation_pvalues(pair_r, pair_n, controls)
    qvalues = adjust_pvalues(pvalues, config.correction)
    keep = (np.abs(pair_r) >= config.threshold) & (qvalues <= config.alpha)
    if config.sign != "both":
        keep &= pair_r > 0 if config.sign == "positive" else pair_r < 0
    genes = [str(gene) for gene in kept.index]
    labels = np.array(genes, dtype=object)
    significant = pd.DataFrame(
        {
            "gene_a": labels[rows[keep]],
            "gene_b": labels[cols[keep]],
            "correlation": pair_r[keep],
            "p_value": pvalues[keep],
            "q_value": qvalues[keep],
            "samples": pair_n[keep],
        }
    ).sort_values(["q_value", "gene_a", "gene_b"], ignore_index=True)
    untestable = int((~testable).sum())
    if untestable:
        notes.append(f"{untestable} gene pairs share too few varying samples and were not tested.")
    return CoexpressionResult(
        config=config,
        genes=genes,
        samples=samples,
        correlation=pd.DataFrame(r, index=genes, columns=genes),
        significant=significant,
        all_correlations=pair_r,
        pairs_tested=len(pair_r),
        pairs_untestable=untestable,
        excluded=dict(sorted(excluded.items())),
        notes=notes,
        source=matrix,
    )


def coexpression_table(result: CoexpressionResult, name: str = "coexpression") -> InteractionTable:
    """Convert significant associations to interaction records of class ``correlation``."""
    found = result.significant
    data: dict[str, Any] = dict.fromkeys(CANONICAL_COLUMNS)
    data.update(
        source_gene=found["gene_a"],
        target_gene=found["gene_b"],
        interaction_type=[
            "positive_coexpression" if r > 0 else "negative_coexpression" for r in found["correlation"]
        ],
        evidence_source=f"{result.config.method} correlation, {result.samples} samples",
        evidence_class="correlation",
        direction="undirected",
        weight=found["correlation"],
        p_value=found["p_value"],
        q_value=found["q_value"],
        n_samples=found["samples"],
    )
    records = pd.DataFrame(data, index=found.index).astype(object)
    records.insert(0, "line", None)
    records.insert(0, "dataset", name)
    records.insert(0, "record_id", range(1, len(records) + 1))
    source = result.source
    return InteractionTable(
        records=records,
        name=name,
        path=source.path if source else None,
        sha256=source.sha256 if source else None,
        input_format="expression",
        nodes={gene: {} for gene in result.genes},
        notes=[Issue("info", "coexpression", note) for note in result.notes],
    )


def coexpression_network(
    result: CoexpressionResult,
    name: str = "coexpression",
    organism: str | None = None,
    condition: str | None = None,
) -> BiologicalNetwork:
    """Build the undirected network. Edge weight is ``|r|``; the sign is kept separately."""
    config = BuildConfig(network_type="undirected", kind="coexpression", weight_source="auto")
    return build_network(coexpression_table(result, name), config, name, organism, condition)
