"""Pairwise comparison of biological networks."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from itertools import combinations
from pathlib import Path
from typing import Any

import networkx as nx
import numpy as np
import pandas as pd
from scipy import stats

from genenetwork.centrality import centrality_analysis
from genenetwork.communities import (
    adjusted_rand_index,
    detect_communities,
    normalized_mutual_information,
)
from genenetwork.network_builder import BiologicalNetwork, undirected_projection
from genenetwork.parser import read_rows
from genenetwork.utils import ConfigError, IncompatibleNetworksError, InputError, rank_descending

COMPARISON_METRICS = ("degree", "betweenness", "pagerank")


@dataclass
class ComparisonResult:
    """Comparison of one pair of networks."""

    first: str
    second: str
    summary: dict[str, Any]
    nodes: pd.DataFrame
    edges: pd.DataFrame
    rank_changes: pd.DataFrame
    differences: list[str] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)


def jaccard(first: set[Any], second: set[Any]) -> float | None:
    """Shared members divided by all members; None when both sets are empty."""
    union = first | second
    return len(first & second) / len(union) if union else None


def overlap_coefficient(first: set[Any], second: set[Any]) -> float | None:
    """Shared members divided by the size of the smaller set."""
    smaller = min(len(first), len(second))
    return len(first & second) / smaller if smaller else None


def compatibility_differences(
    first: BiologicalNetwork, second: BiologicalNetwork, mapped: bool = False
) -> tuple[list[str], list[str]]:
    """Return (blocking differences, differences that only need documenting)."""
    blocking: list[str] = []
    documented: list[str] = []
    if first.kind != second.kind:
        blocking.append(f"network kind: {first.kind} versus {second.kind}")
    if first.directed != second.directed:
        words = ["directed" if n.directed else "undirected" for n in (first, second)]
        blocking.append(f"edge direction: {words[0]} versus {words[1]}")
    if first.organism and second.organism and first.organism.lower() != second.organism.lower():
        text = f"organism: {first.organism} versus {second.organism}"
        (documented if mapped else blocking).append(text + ("" if mapped else " without an ortholog map"))
    if first.weighted != second.weighted:
        documented.append("edge weights: only one network is weighted")
    if (first.condition or "") != (second.condition or ""):
        documented.append(
            f"condition: {first.condition or 'not given'} versus {second.condition or 'not given'}"
        )
    for key in ("confidence", "aggregation", "evidence_policy", "weight_column"):
        a, b = first.parameters.get(key), second.parameters.get(key)
        if a != b:
            documented.append(f"{key}: {a} versus {b}")
    return blocking, documented


def read_node_map(path: str | Path) -> dict[str, str]:
    """Read a two-column table that maps identifiers of one network to another."""
    path = Path(path)
    delimiter = "," if ".csv" in path.name.lower() else "\t"
    header, body, malformed = read_rows(path, delimiter)
    if malformed or len(header) != 2:
        raise InputError(f"{path.name} must have a header and exactly two columns.")
    pairs = [(cells[0], cells[1]) for _, cells in body if cells[0] and cells[1]]
    for side, name in ((0, "first"), (1, "second")):
        values = [pair[side] for pair in pairs]
        repeated = sorted({v for v in values if values.count(v) > 1})
        if repeated:
            raise InputError(
                f"{path.name}: the {name} column repeats {', '.join(repeated[:10])}. Only "
                "one-to-one mappings are supported; resolve one-to-many orthologs first."
            )
    return dict(pairs)


def map_nodes(network: BiologicalNetwork, mapping: Mapping[str, str]) -> BiologicalNetwork:
    """Return a copy with renamed genes. Unmapped genes keep their name with a prefix."""
    names = {node: mapping.get(node, f"{network.name}:{node}") for node in network.graph}
    graph = nx.relabel_nodes(network.graph, names, copy=True)
    return BiologicalNetwork(
        graph=graph,
        name=network.name,
        kind=network.kind,
        weighted=network.weighted,
        distance_transform=network.distance_transform,
        organism=network.organism,
        condition=network.condition,
        records=network.records,
        issues=network.issues,
        malformed=network.malformed,
        inputs=network.inputs,
        parameters=network.parameters,
    )


def _edge_set(graph: nx.Graph) -> set[tuple[str, str]]:
    if graph.is_directed():
        return set(graph.edges())
    return {(min(u, v), max(u, v)) for u, v in graph.edges()}


def _weights(graph: nx.Graph, pair: tuple[str, str]) -> float:
    return float(graph.edges[pair].get("weight", 1.0)) if graph.has_edge(*pair) else np.nan


def compare_pair(
    first: BiologicalNetwork,
    second: BiologicalNetwork,
    metrics: Sequence[str] = COMPARISON_METRICS,
    allow_incompatible: bool = False,
    mapped: bool = False,
    algorithm: str = "louvain",
    seed: int = 42,
) -> ComparisonResult:
    """Compare two networks.

    Raises:
        IncompatibleNetworksError: The networks differ in kind, direction or organism and
            ``allow_incompatible`` is False.
    """
    blocking, documented = compatibility_differences(first, second, mapped)
    if blocking and not allow_incompatible:
        raise IncompatibleNetworksError(
            f"{first.name} and {second.name} are defined differently ({'; '.join(blocking)}). "
            "Allow incompatible networks explicitly to compare them anyway."
        )
    notes: list[str] = []
    a, b = first.topology(), second.topology()
    if first.self_loops or second.self_loops:
        notes.append(
            f"Self-interactions are not compared ({first.name}: {first.self_loops}, "
            f"{second.name}: {second.self_loops})."
        )
    if a.is_directed() != b.is_directed():
        a, b = undirected_projection(a), undirected_projection(b)
        notes.append("Direction was ignored because only one network is directed.")
    nodes_a, nodes_b = set(a), set(b)
    shared = nodes_a & nodes_b
    edges_a, edges_b = _edge_set(a), _edge_set(b)
    common = edges_a & edges_b
    within_a = {edge for edge in edges_a if edge[0] in shared and edge[1] in shared}
    within_b = {edge for edge in edges_b if edge[0] in shared and edge[1] in shared}
    degrees_a = np.array([d for _, d in a.degree()], dtype=float)
    degrees_b = np.array([d for _, d in b.degree()], dtype=float)
    if nodes_a != nodes_b:
        notes.append(
            f"Node sets differ. Edge Jaccard is given for all edges and for edges among the "
            f"{len(shared)} shared genes; ranks and modules use shared genes only."
        )
    summary: dict[str, Any] = {
        "nodes_first": len(nodes_a),
        "nodes_second": len(nodes_b),
        "shared_nodes": len(shared),
        "unique_nodes_first": len(nodes_a - nodes_b),
        "unique_nodes_second": len(nodes_b - nodes_a),
        "node_jaccard": jaccard(nodes_a, nodes_b),
        "edges_first": len(edges_a),
        "edges_second": len(edges_b),
        "shared_edges": len(common),
        "unique_edges_first": len(edges_a - edges_b),
        "unique_edges_second": len(edges_b - edges_a),
        "edge_jaccard": jaccard(edges_a, edges_b),
        "edge_jaccard_shared_nodes": jaccard(within_a, within_b),
        "edge_overlap_coefficient": overlap_coefficient(edges_a, edges_b),
        "degree_ks_distance": None,
        "degree_wasserstein": None,
        "mean_degree_difference": None,
    }
    if len(degrees_a) and len(degrees_b):
        summary["degree_ks_distance"] = float(stats.ks_2samp(degrees_a, degrees_b).statistic)
        summary["degree_wasserstein"] = float(stats.wasserstein_distance(degrees_a, degrees_b))
        summary["mean_degree_difference"] = float(degrees_b.mean() - degrees_a.mean())

    if first.weighted and second.weighted and len(common) >= 3:
        x = np.array([_weights(a, edge) for edge in sorted(common)])
        y = np.array([_weights(b, edge) for edge in sorted(common)])
        summary["shared_edge_weight_spearman"] = _spearman(x, y)

    signed = [(a.edges[e].get("sign", 0), b.edges[e].get("sign", 0)) for e in sorted(common)]
    summary["shared_edges_with_opposite_sign"] = sum(x * y < 0 for x, y in signed)

    ranks = _rank_changes(first, second, a, b, sorted(shared), metrics, summary, seed)
    if len(shared) >= 2:
        one = detect_communities(first, algorithm, seed=seed).membership
        two = detect_communities(second, algorithm, seed=seed).membership
        left = {gene: one[gene] for gene in sorted(shared)}
        right = {gene: two[gene] for gene in sorted(shared)}
        summary["community_algorithm"] = algorithm
        summary["community_ari"] = adjusted_rand_index(left, right)
        summary["community_nmi"] = normalized_mutual_information(left, right)
    node_rows = pd.DataFrame(
        [
            {"gene": gene, "status": _status(gene in nodes_a, gene in nodes_b, first, second)}
            for gene in sorted(nodes_a | nodes_b)
        ]
    )
    edge_rows = pd.DataFrame(
        [
            {
                "source_gene": u,
                "target_gene": v,
                "status": _status((u, v) in edges_a, (u, v) in edges_b, first, second),
                "weight_first": _weights(a, (u, v)),
                "weight_second": _weights(b, (u, v)),
            }
            for u, v in sorted(edges_a | edges_b)
        ],
        columns=["source_gene", "target_gene", "status", "weight_first", "weight_second"],
    )
    return ComparisonResult(
        first=first.name,
        second=second.name,
        summary=summary,
        nodes=node_rows,
        edges=edge_rows,
        rank_changes=ranks,
        differences=[*blocking, *documented],
        notes=notes,
    )


def _status(in_first: bool, in_second: bool, first: BiologicalNetwork, second: BiologicalNetwork) -> str:
    if in_first and in_second:
        return "shared"
    return f"only {first.name}" if in_first else f"only {second.name}"


def _spearman(x: np.ndarray, y: np.ndarray) -> float | None:
    if len(x) < 3 or np.ptp(x) == 0 or np.ptp(y) == 0:
        return None
    return float(np.corrcoef(stats.rankdata(x), stats.rankdata(y))[0, 1])


def _rank_changes(
    first: BiologicalNetwork, second: BiologicalNetwork, a: nx.Graph, b: nx.Graph,
    shared: list[str], metrics: Sequence[str], summary: dict[str, Any], seed: int,
) -> pd.DataFrame:  # fmt: skip
    """Rank shared genes in both networks. Positive change = higher rank in the second."""
    frame = pd.DataFrame({"gene": shared})
    if not shared:
        return frame
    tables = []
    for network, graph in ((first, a), (second, b)):
        view = BiologicalNetwork(graph=graph, name=network.name, weighted=network.weighted)
        result = centrality_analysis(view, metrics, seed=seed)
        tables.append(result.table.set_index("gene").loc[shared])
    for metric in tables[0].columns:
        if metric.endswith("_rank"):
            continue
        one, two = tables[0][metric], tables[1][metric]
        rank_one, rank_two = rank_descending(one), rank_descending(two)
        frame[f"{metric}_rank_first"] = rank_one.to_numpy()
        frame[f"{metric}_rank_second"] = rank_two.to_numpy()
        frame[f"{metric}_rank_change"] = (rank_one - rank_two).to_numpy()
        both = one.notna() & two.notna()
        summary[f"{metric}_rank_spearman"] = _spearman(rank_one[both].to_numpy(), rank_two[both].to_numpy())
    return frame


def compare_networks(
    networks: Sequence[BiologicalNetwork],
    metrics: Sequence[str] = COMPARISON_METRICS,
    allow_incompatible: bool = False,
    mapped: bool = False,
    algorithm: str = "louvain",
    seed: int = 42,
) -> list[ComparisonResult]:
    """Compare every pair of networks."""
    if len(networks) < 2:
        raise ConfigError("At least two networks are needed for a comparison.")
    names = [network.name for network in networks]
    if len(set(names)) != len(names):
        raise ConfigError(f"Network names must be unique: {', '.join(names)}.")
    return [
        compare_pair(x, y, metrics, allow_incompatible, mapped, algorithm, seed)
        for x, y in combinations(networks, 2)
    ]


def comparison_table(results: Sequence[ComparisonResult]) -> pd.DataFrame:
    """Return one row per network pair."""
    return pd.DataFrame([{"first": r.first, "second": r.second, **r.summary} for r in results])
