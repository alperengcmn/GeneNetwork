"""Node centrality.

Conventions: ``weight`` is tie strength and is used by eigenvector centrality and
PageRank; ``distance`` is derived from it and is used by the path-based metrics. In
directed networks closeness, harmonic and eigenvector centrality follow incoming edges,
which is the NetworkX convention.
"""

from __future__ import annotations

import warnings
from collections.abc import Iterable
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, field
from typing import Any

import networkx as nx
import numpy as np
import pandas as pd

from genenetwork.network_builder import BiologicalNetwork, undirected_projection
from genenetwork.statistics import component_order
from genenetwork.utils import AnalysisError, ConfigError, rank_descending

METRICS = (
    "degree", "betweenness", "closeness", "eigenvector", "pagerank", "harmonic", "k_core",
)  # fmt: skip
_CHUNK = 64


@dataclass
class CentralityResult:
    """Centrality values, ranks and notes about how they were obtained."""

    table: pd.DataFrame
    metrics: list[str]
    notes: list[str] = field(default_factory=list)


def parse_metrics(names: Iterable[str]) -> list[str]:
    """Expand ``all`` and reject unknown metric names."""
    requested = [name.strip().lower().replace("-", "_") for name in names if name.strip()]
    if not requested or "all" in requested:
        return list(METRICS)
    unknown = sorted(set(requested) - set(METRICS))
    if unknown:
        raise ConfigError(f"Unknown centrality: {', '.join(unknown)}. Choose from {', '.join(METRICS)}.")
    return [metric for metric in METRICS if metric in requested]


def _partial_betweenness(args: tuple[nx.Graph, list[str], str | None]) -> dict[str, float]:
    graph, sources, distance = args
    result: dict[str, float] = nx.betweenness_centrality_subset(
        graph, sources=sources, targets=list(graph), normalized=False, weight=distance
    )
    return result


def betweenness(
    graph: nx.Graph,
    distance: str | None = None,
    samples: int | None = None,
    seed: int = 42,
    threads: int = 1,
) -> dict[str, float]:
    """Normalised betweenness centrality.

    Source nodes are always processed in the same fixed chunks, so the result does not
    depend on the number of worker processes.
    """
    n = len(graph)
    if n < 3:
        return dict.fromkeys(graph, 0.0)
    if samples is not None and samples < n:
        approximate: dict[str, float] = nx.betweenness_centrality(
            graph, k=samples, weight=distance, seed=seed
        )
        return approximate
    bare: nx.Graph = nx.DiGraph() if graph.is_directed() else nx.Graph()
    bare.add_nodes_from(graph)
    if distance:
        bare.add_weighted_edges_from(graph.edges(data=distance), weight=distance)
    else:
        bare.add_edges_from(graph.edges())
    nodes = list(bare)
    jobs = [(bare, nodes[i : i + _CHUNK], distance) for i in range(0, n, _CHUNK)]
    if threads > 1 and len(jobs) > 1:
        with ProcessPoolExecutor(max_workers=min(threads, len(jobs))) as pool:
            parts = list(pool.map(_partial_betweenness, jobs))
    else:
        parts = [_partial_betweenness(job) for job in jobs]
    pairs = (n - 1) * (n - 2) if graph.is_directed() else (n - 1) * (n - 2) / 2
    return {node: sum(part[node] for part in parts) / pairs for node in nodes}


def eigenvector(
    graph: nx.Graph, weight: str | None = None, max_iter: int = 1000, tol: float = 1e-10
) -> tuple[dict[str, float], list[str]]:
    """Eigenvector centrality of the largest (strongly) connected component.

    Across components the leading eigenvector is not unique, so nodes outside the largest
    component get NaN rather than an arbitrary value.
    """
    notes: list[str] = []
    values = dict.fromkeys(graph, float("nan"))
    if not len(graph):
        return values, notes
    components = component_order(graph, strong=True)
    largest = components[0]
    kind = "strongly connected component" if graph.is_directed() else "component"
    if len(largest) < 2:
        notes.append(f"Eigenvector centrality is undefined: every {kind} has a single node.")
        return values, notes
    if len(components) > 1:
        tied = sum(len(c) == len(largest) for c in components) > 1
        notes.append(
            f"Eigenvector centrality covers the largest {kind} ({len(largest)} of {len(graph)} "
            "nodes); it is undefined elsewhere."
            + (" Several components share this size; the first by label was used." if tied else "")
        )
    part = graph.subgraph(sorted(largest))
    try:
        scores = nx.eigenvector_centrality(part, max_iter=max_iter, tol=tol, weight=weight)
    except nx.PowerIterationFailedConvergence:
        notes.append(f"Power iteration did not converge in {max_iter} steps; a dense eigensolver was used.")
        scores = _dense_eigenvector(part, weight)
    values.update(scores)
    return values, notes


def _dense_eigenvector(graph: nx.Graph, weight: str | None) -> dict[str, float]:
    nodes = list(graph)
    matrix = nx.to_numpy_array(graph, nodelist=nodes, weight=weight or "").T.astype(float)
    eigenvalues, vectors = np.linalg.eig(matrix)
    vector = np.abs(np.real(vectors[:, int(np.argmax(np.real(eigenvalues)))]))
    vector = vector / np.linalg.norm(vector)
    return dict(zip(nodes, (float(v) for v in vector), strict=True))


def centrality_analysis(
    network: BiologicalNetwork,
    metrics: Iterable[str] = ("all",),
    betweenness_samples: int | None = None,
    damping: float = 0.85,
    seed: int = 42,
    threads: int = 1,
) -> CentralityResult:
    """Calculate the selected centralities and their ranks."""
    selected = parse_metrics(metrics)
    if not 0 < damping < 1:
        raise ConfigError("PageRank damping must be between 0 and 1.")
    if betweenness_samples is not None and betweenness_samples < 1:
        raise ConfigError("betweenness_samples must be positive.")
    if threads < 1:
        raise ConfigError("threads must be at least 1.")
    original = network.topology()
    if not len(original):
        raise AnalysisError("The network has no nodes.")
    # NetworkX iterates over sets of nodes. Integers keep their order between Python
    # processes, strings do not, and that would change the last digits of sums.
    nodes = sorted(original)
    graph = nx.relabel_nodes(original, {node: i for i, node in enumerate(nodes)}, copy=True)
    weight, distance = network.weight_key, network.distance_key
    n = len(graph)
    notes: list[str] = []
    columns: dict[str, dict[Any, float]] = {}
    if "degree" in selected:
        columns["degree"] = {v: (d / (n - 1) if n > 1 else 0.0) for v, d in graph.degree()}
    if "betweenness" in selected:
        columns["betweenness"] = betweenness(graph, distance, betweenness_samples, seed, threads)
        if betweenness_samples is not None and betweenness_samples < n:
            notes.append(
                f"Betweenness was estimated from {betweenness_samples} of {n} source nodes (seed {seed})."
            )
    if "closeness" in selected:
        columns["closeness"] = nx.closeness_centrality(graph, distance=distance, wf_improved=True)
    if "harmonic" in selected:
        raw = nx.harmonic_centrality(graph, distance=distance)
        columns["harmonic"] = {v: (h / (n - 1) if n > 1 else 0.0) for v, h in raw.items()}
    if "eigenvector" in selected:
        columns["eigenvector"], found = eigenvector(graph, weight)
        notes.extend(found)
    if "pagerank" in selected:
        columns["pagerank"] = _pagerank(graph, damping, weight, notes)
    if "k_core" in selected:
        columns["k_core"] = nx.core_number(undirected_projection(graph))
    if nx.number_of_isolates(graph) or len(component_order(graph)) > 1:
        notes.append(
            "The network is disconnected. Closeness uses the Wasserman-Faust correction; "
            "harmonic centrality counts unreachable nodes as zero."
        )
    table = pd.DataFrame({"gene": nodes})
    for metric in selected:
        table[metric] = [float(columns[metric][i]) for i in range(len(nodes))]
    for metric in selected:
        table[f"{metric}_rank"] = rank_descending(table[metric]).astype("Int64")
    return CentralityResult(table, selected, notes)


def _pagerank(graph: nx.Graph, damping: float, weight: str | None, notes: list[str]) -> dict[str, float]:
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            result: dict[str, float] = nx.pagerank(
                graph, alpha=damping, weight=weight, max_iter=1000, tol=1e-12
            )
    except nx.PowerIterationFailedConvergence:
        notes.append("PageRank did not converge and is reported as missing.")
        return dict.fromkeys(graph, float("nan"))
    return result
