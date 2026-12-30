"""Attach gene annotations to network nodes."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from genenetwork.network_builder import BiologicalNetwork
from genenetwork.parser import Issue, detect_format, is_missing, is_missing_identifier, read_rows
from genenetwork.utils import InputError

GENE_COLUMNS = ("gene", "gene_id", "gene_symbol", "symbol", "id", "name", "node")


def read_metadata(path: str | Path, gene_column: str | None = None) -> pd.DataFrame:
    """Read a gene metadata table indexed by gene identifier."""
    path = Path(path)
    kind = detect_format(path)
    if kind not in {"csv", "tsv", "text"}:
        raise InputError("Gene metadata must be a CSV or TSV file.")
    header, body, malformed = read_rows(path, "," if kind == "csv" else "\t")
    if malformed:
        raise InputError(f"{path.name}, line {malformed[0].line}: {malformed[0].message}")
    if gene_column is None:
        lowered = {column.lower().replace(" ", "_"): column for column in reversed(header)}
        gene_column = next((lowered[name] for name in GENE_COLUMNS if name in lowered), None)
        if gene_column is None:
            raise InputError(f"{path.name}: no gene column found in {', '.join(header)}.")
    elif gene_column not in header:
        raise InputError(f"{path.name} has no column {gene_column!r}.")
    frame = pd.DataFrame([cells for _, cells in body], columns=header, dtype=object)
    if frame[gene_column].map(is_missing_identifier).any():
        raise InputError(f"{path.name} contains rows without a gene identifier.")
    duplicated = frame[gene_column][frame[gene_column].duplicated()]
    if len(duplicated):
        raise InputError(f"{path.name} has more than one row for: {', '.join(sorted(set(duplicated))[:10])}.")
    return frame.set_index(gene_column)


def attach_metadata(
    network: BiologicalNetwork, metadata: pd.DataFrame, add_missing_nodes: bool = False
) -> None:
    """Add metadata columns as node attributes, in place.

    Args:
        network: Network to annotate.
        metadata: Table indexed by gene.
        add_missing_nodes: Add genes that occur only in the metadata as isolated nodes.
    """
    genes = set(network.graph)
    known = set(metadata.index)
    only_metadata = sorted(known - genes)
    without = sorted(genes - known)
    if only_metadata:
        if add_missing_nodes:
            network.graph.add_nodes_from(only_metadata)
        network.issues.append(
            Issue(
                "info",
                "metadata_only_genes",
                f"{len(only_metadata)} genes occur only in the metadata and were "
                f"{'added as isolated nodes' if add_missing_nodes else 'not added'}.",
            )
        )
    if without:
        network.issues.append(
            Issue("info", "genes_without_metadata", f"{len(without)} network genes have no metadata.")
        )
    for gene in network.graph:
        if gene in known:
            for column, value in metadata.loc[gene].items():
                if not is_missing(value):
                    network.graph.nodes[gene][str(column)] = value
