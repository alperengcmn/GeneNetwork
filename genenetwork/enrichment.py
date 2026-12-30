"""Over-representation analysis from local annotation files.

The test is the one-sided hypergeometric test. Terms, gene sets and background always come
from the user's files; nothing is bundled and nothing is guessed.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from genenetwork.coexpression import CORRECTIONS, adjust_pvalues
from genenetwork.parser import detect_format, is_missing, is_missing_identifier, open_text, read_rows
from genenetwork.utils import AnalysisError, ConfigError, InputError, sha256_file

RESULT_COLUMNS = [
    "query", "category", "term_id", "term_name", "overlap", "query_size", "term_size",
    "background_size", "enrichment_ratio", "p_value", "p_adjusted", "significant", "overlap_genes",
]  # fmt: skip


@dataclass
class AnnotationSet:
    """Gene sets with the provenance needed to interpret them."""

    terms: dict[str, tuple[str, str, frozenset[str]]]  # id -> (name, category, genes)
    source: str
    version: str | None = None
    organism: str | None = None
    retrieved: str | None = None
    path: str | None = None
    sha256: str | None = None

    @property
    def genes(self) -> set[str]:
        """All annotated genes."""
        return set().union(*(genes for _, _, genes in self.terms.values()))

    def provenance(self) -> dict[str, Any]:
        """Return metadata for reports."""
        return {
            "source": self.source,
            "version": self.version,
            "retrieved": self.retrieved,
            "organism": self.organism,
            "path": self.path,
            "sha256": self.sha256,
            "terms": len(self.terms),
            "annotated_genes": len(self.genes),
        }


@dataclass
class EnrichmentResult:
    """Tested terms with provenance, parameters and notes."""

    table: pd.DataFrame
    parameters: dict[str, Any]
    annotation: dict[str, Any]
    notes: list[str] = field(default_factory=list)

    @property
    def significant(self) -> pd.DataFrame:
        """Rows that pass the adjusted p-value threshold."""
        return self.table[self.table["significant"].astype(bool)].reset_index(drop=True)


def read_annotations(
    path: str | Path,
    source: str | None = None,
    version: str | None = None,
    organism: str | None = None,
    retrieved: str | None = None,
) -> AnnotationSet:
    """Read gene sets from GMT or from a long table.

    GMT lines are ``term_id<TAB>description<TAB>gene...``. Tables need the columns
    ``term_id`` and ``gene``, and may have ``term_name`` and ``category``.
    """
    path = Path(path)
    collected: dict[str, tuple[str, str, set[str]]] = {}
    if path.name.lower().removesuffix(".gz").endswith(".gmt"):
        for number, line in enumerate(open_text(path).read().splitlines(), start=1):
            if not line.strip():
                continue
            cells = line.split("\t")
            if len(cells) < 3:
                raise InputError(f"{path.name}, line {number}: a GMT line needs 3 or more fields.")
            term = cells[0].strip()
            if term in collected:
                raise InputError(f"{path.name}, line {number}: term {term!r} is repeated.")
            genes = {cell.strip() for cell in cells[2:] if cell.strip()}
            collected[term] = (cells[1].strip() or term, source or "gene sets", genes)
    else:
        kind = detect_format(path)
        if kind not in {"csv", "tsv", "text"}:
            raise InputError("Annotations must be a GMT, CSV or TSV file.")
        header, body, malformed = read_rows(path, "," if kind == "csv" else "\t")
        if malformed:
            raise InputError(f"{path.name}, line {malformed[0].line}: {malformed[0].message}")
        lowered = [column.lower() for column in header]
        if "term_id" not in lowered or "gene" not in lowered:
            raise InputError(f"{path.name} needs the columns term_id and gene.")
        for line_number, cells in body:
            row = dict(zip(lowered, cells, strict=True))
            if is_missing(row["term_id"]) or is_missing_identifier(row["gene"]):
                raise InputError(f"{path.name}, line {line_number}: term_id or gene is missing.")
            term = row["term_id"]
            name = row.get("term_name") or term
            category = row.get("category") or source or "gene sets"
            collected.setdefault(term, (name, category, set()))[2].add(row["gene"])
    if not collected:
        raise InputError(f"{path.name} contains no gene sets.")
    return AnnotationSet(
        {k: (n, c, frozenset(g)) for k, (n, c, g) in sorted(collected.items())},
        source=source or path.name,
        version=version,
        organism=organism,
        retrieved=retrieved,
        path=str(path),
        sha256=sha256_file(path),
    )


def enrichment_analysis(
    queries: Mapping[str, Iterable[str]],
    annotations: AnnotationSet,
    background: Iterable[str],
    correction: str = "bh",
    alpha: float = 0.05,
    min_term_size: int = 3,
    max_term_size: int = 500,
    scope: str = "all",
    background_label: str = "user supplied",
) -> EnrichmentResult:
    """Test gene lists for over-represented terms.

    With background size N, term size K, query size n and overlap k the p-value is
    ``P(X >= k)`` for ``X ~ Hypergeometric(N, K, n)``.

    Args:
        queries: Named gene lists, for example network modules.
        annotations: Gene sets.
        background: Genes that could have been selected. It is reduced to annotated genes,
            because unannotated genes can never contribute to an overlap.
        correction: Multiple testing method.
        alpha: Threshold on the adjusted p-value.
        min_term_size: Smallest term size, counted inside the background.
        max_term_size: Largest term size, counted inside the background.
        scope: ``"all"`` corrects over all queries and terms together; ``"query"`` corrects
            within each query.
        background_label: Description of the background used in reports.
    """
    if correction not in CORRECTIONS:
        raise ConfigError(f"Unknown correction {correction!r}.")
    if scope not in {"all", "query"}:
        raise ConfigError("scope must be 'all' or 'query'.")
    if not 0 < alpha <= 1:
        raise ConfigError("alpha must be in (0, 1].")
    if not 1 <= min_term_size <= max_term_size:
        raise ConfigError("Term sizes must satisfy 1 <= min_term_size <= max_term_size.")
    supplied = set(background)
    universe = supplied & annotations.genes
    if not universe:
        raise AnalysisError("No background gene is annotated. Check that identifiers and organism match.")
    notes: list[str] = []
    if len(universe) < len(supplied):
        notes.append(
            f"{len(supplied) - len(universe)} of {len(supplied)} background genes have no "
            "annotation and were left out of the test."
        )
    if annotations.version is None and annotations.retrieved is None:
        notes.append("The annotation version or retrieval date was not provided.")
    terms = {
        term: (name, category, genes & universe)
        for term, (name, category, genes) in annotations.terms.items()
        if min_term_size <= len(genes & universe) <= max_term_size
    }
    if not terms:
        raise AnalysisError("No term passes the size limits within the background.")
    rows: list[dict[str, Any]] = []
    for label, genes in queries.items():
        members = set(genes)
        outside = members - supplied
        if outside:
            notes.append(f"{label}: {len(outside)} genes are not in the background and were ignored.")
        tested = members & universe
        if not tested:
            notes.append(f"{label}: no annotated gene, not tested.")
            continue
        for term, (name, category, term_genes) in terms.items():
            overlap = tested & term_genes
            k, n, big_k, big_n = len(overlap), len(tested), len(term_genes), len(universe)
            rows.append(
                {
                    "query": str(label),
                    "category": category,
                    "term_id": term,
                    "term_name": name,
                    "overlap": k,
                    "query_size": n,
                    "term_size": big_k,
                    "background_size": big_n,
                    "enrichment_ratio": (k / n) / (big_k / big_n),
                    "p_value": hypergeometric_pvalue(k, n, big_k, big_n),
                    "overlap_genes": ";".join(sorted(overlap)),
                }
            )
    table = pd.DataFrame(rows, columns=RESULT_COLUMNS)
    if len(table):
        if scope == "all":
            table["p_adjusted"] = adjust_pvalues(table["p_value"].to_numpy(dtype=float), correction)
        else:
            for _, index in table.groupby("query").groups.items():
                table.loc[index, "p_adjusted"] = adjust_pvalues(
                    table.loc[index, "p_value"].to_numpy(dtype=float), correction
                )
        table["p_adjusted"] = table["p_adjusted"].astype(float)
        table["significant"] = table["p_adjusted"] <= alpha
        table = table.sort_values(["p_adjusted", "p_value", "query", "term_id"], ignore_index=True)
    return EnrichmentResult(
        table,
        {
            "test": "one-sided hypergeometric",
            "correction": correction,
            "correction_scope": scope,
            "alpha": alpha,
            "min_term_size": min_term_size,
            "max_term_size": max_term_size,
            "background": background_label,
            "background_supplied": len(supplied),
            "background_annotated": len(universe),
            "tests": len(table),
        },
        annotations.provenance(),
        notes,
    )


def hypergeometric_pvalue(k: int, n: int, big_k: int, big_n: int) -> float:
    """Return P(X >= k) when drawing n of N genes, K of which carry the term."""
    return float(np.clip(stats.hypergeom.sf(k - 1, big_n, big_k, n), 0.0, 1.0))


def read_enrichment_results(path: str | Path, source: str | None = None) -> EnrichmentResult:
    """Import results exported from g:Profiler (CSV) or Enrichr (text table).

    Values are taken over unchanged. Quantities the export lacks stay missing.
    """
    path = Path(path)
    delimiter = "," if ".csv" in path.name.lower() else "\t"
    header, body, malformed = read_rows(path, delimiter)
    if malformed:
        raise InputError(f"{path.name}, line {malformed[0].line}: {malformed[0].message}")
    columns = set(header)
    rows: list[dict[str, Any]] = []
    notes: list[str] = []
    if {"source", "term_name", "term_id", "adjusted_p_value"} <= columns:
        tool = "g:Profiler export"
        notes.append("g:Profiler exports adjusted p-values only; raw p-values are missing.")
        for _, cells in body:
            row = dict(zip(header, cells, strict=True))
            size = {
                key: _number(row.get(name))
                for key, name in (
                    ("overlap", "intersection_size"), ("query_size", "query_size"),
                    ("term_size", "term_size"), ("background_size", "effective_domain_size"),
                )
            }  # fmt: skip
            k, n, big_k, big_n = (
                size[key] for key in ("overlap", "query_size", "term_size", "background_size")
            )
            rows.append(
                {
                    "query": "imported",
                    "category": row["source"],
                    "term_id": row["term_id"],
                    "term_name": row["term_name"],
                    **size,
                    "enrichment_ratio": (k / n) / (big_k / big_n),
                    "p_value": np.nan,
                    "p_adjusted": _number(row["adjusted_p_value"]),
                    "overlap_genes": (row.get("intersections") or "").replace(",", ";"),
                }
            )
    elif {"Term", "Overlap", "P-value", "Adjusted P-value", "Genes"} <= columns:
        tool = "Enrichr export"
        notes.append("Enrichr reports overlaps without query and background sizes.")
        for _, cells in body:
            row = dict(zip(header, cells, strict=True))
            overlap, _, size_text = row["Overlap"].partition("/")
            rows.append(
                {
                    "query": "imported",
                    "category": row.get("Gene_set") or source or "Enrichr",
                    "term_id": row["Term"],
                    "term_name": row["Term"],
                    "overlap": _number(overlap),
                    "query_size": np.nan,
                    "term_size": _number(size_text),
                    "background_size": np.nan,
                    "enrichment_ratio": np.nan,
                    "p_value": _number(row["P-value"]),
                    "p_adjusted": _number(row["Adjusted P-value"]),
                    "overlap_genes": row["Genes"],
                }
            )
    else:
        raise InputError(f"{path.name} is not a recognised g:Profiler or Enrichr export.")
    table = pd.DataFrame(rows, columns=RESULT_COLUMNS)
    table["significant"] = table["p_adjusted"].astype(float) <= 0.05
    return EnrichmentResult(
        table,
        {"test": f"as reported by the {tool}", "alpha": 0.05, "tests": len(table)},
        {"source": source or tool, "version": None, "path": str(path), "sha256": sha256_file(path)},
        notes,
    )


def _number(value: str | None) -> float:
    try:
        return float(value) if value else np.nan
    except ValueError:
        raise InputError(f"{value!r} is not a number.") from None
