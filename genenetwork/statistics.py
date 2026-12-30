"""Network-level statistics and degree analysis.

All metrics use the loop-free topology. Functions return ``None`` together with a note
when a quantity is undefined, instead of a misleading number.
"""

from __future__ import annotations

import math
from collections import Counter
from typing import Any

import networkx as nx
import numpy as np
import pandas as pd
from scipy.sparse import csr_array
from scipy.sparse.csgraph import dijkstra

from genenetwork.network_builder import BiologicalNetwork, undirected_projection
from genenetwork.utils import rank_descending

#: Exact all-pairs paths are computed up to this component size by default.
DEFAULT_PATH_LIMIT = 5000


def component_order(graph: Any, strong: bool = False) -> list[set[str]]:
    """Return components by decreasing size; ties are broken by the smallest label."""
    if graph.is_directed():
        finder = nx.strongly_connected_components if strong else nx.weakly_connected_components
        components = [set(c) for c in finder(graph)]
    else:
        components = [set(c) for c in nx.connected_components(graph)]
    return sorted(components, key=lambda c: (-len(c), min(c)))


def path_statistics(graph: nx.Graph, limit: int = DEFAULT_PATH_LIMIT) -> dict[str, Any]:
    """Return unweighted diameter and mean shortest path of the largest component.

    For directed graphs the largest strongly connected component is used, because only
    there does a directed path exist between every ordered pair.
    """
    result: dict[str, Any] = {
        "path_scope": None,
        "path_nodes": 0,
        "diameter": None,
        "average_shortest_path_length": None,
        "path_note": None,
    }
    if graph.number_of_nodes() == 0:
        result["path_note"] = "The network has no nodes."
        return result
    components = component_order(graph, strong=True)
    largest = components[0]
    kind = "strongly connected component" if graph.is_directed() else "connected component"
    whole = len(components) == 1
    result["path_scope"] = "whole network" if whole else f"largest {kind}"
    result["path_nodes"] = len(largest)
    notes: list[str] = []
    if not whole:
        notes.append(
            f"The network has {len(components)} {kind}s, so distances between them are infinite. "
            f"Values describe only the largest one ({len(largest)} of {len(graph)} nodes)."
        )
    if len(largest) < 2:
        notes.append(f"The largest {kind} has one node, so path lengths are undefined.")
    elif len(largest) > limit:
        notes.append(f"Skipped: the component has more than {limit} nodes (path_limit).")
    else:
        nodes = sorted(largest)
        index = {node: i for i, node in enumerate(nodes)}
        pairs = [(index[u], index[v]) for u, v in graph.edges() if u in index and v in index]
        rows, cols = np.array(pairs, dtype=np.int32).T
        n = len(nodes)
        matrix = csr_array((np.ones(len(pairs)), (rows, cols)), shape=(n, n))
        longest, total = 0.0, 0.0
        for start in range(0, n, 256):
            block = dijkstra(
                matrix,
                directed=graph.is_directed(),
                indices=np.arange(start, min(start + 256, n)),
                unweighted=True,
            )
            longest = max(longest, float(block.max()))
            total += float(block.sum())
        result["diameter"] = int(longest)
        result["average_shortest_path_length"] = total / (n * (n - 1))
    result["path_note"] = " ".join(notes) or None
    return result


def network_statistics(network: BiologicalNetwork, path_limit: int = DEFAULT_PATH_LIMIT) -> dict[str, Any]:
    """Calculate the network summary."""
    graph = network.topology()
    simple = undirected_projection(graph)
    n, m = graph.number_of_nodes(), graph.number_of_edges()
    directed = graph.is_directed()
    components = component_order(graph)
    degrees = [d for _, d in graph.degree()]
    stats: dict[str, Any] = {
        "directed": directed,
        "weighted": network.weighted,
        "nodes": n,
        "edges": network.graph.number_of_edges(),
        "edges_without_self_loops": m,
        "self_loops": network.self_loops,
        "isolated_nodes": sum(d == 0 for d in degrees),
        "density": nx.density(graph) if n > 1 else None,
        "average_degree": float(np.mean(degrees)) if n else None,
        "median_degree": float(np.median(degrees)) if n else None,
        "max_degree": max(degrees, default=None),
        "connected_components": len(components),
        "largest_component_nodes": len(components[0]) if components else 0,
        "largest_component_fraction": len(components[0]) / n if n else None,
        "average_clustering": nx.average_clustering(simple) if n else None,
        "transitivity": nx.transitivity(simple) if n else None,
        "degree_assortativity": _assortativity(simple),
    }
    if directed:
        strong = component_order(graph, strong=True)
        stats["strongly_connected_components"] = len(strong)
        stats["largest_strong_component_nodes"] = len(strong[0]) if strong else 0
        stats["reciprocity"] = nx.overall_reciprocity(graph) if m else None
        stats["is_acyclic"] = nx.is_directed_acyclic_graph(graph)
    stats.update(path_statistics(graph, path_limit))
    return stats


def _assortativity(graph: nx.Graph) -> float | None:
    """Pearson correlation of degrees across edges; None when all ends are equal."""
    ends = [(graph.degree(u), graph.degree(v)) for u, v in graph.edges()]
    if len({d for pair in ends for d in pair}) < 2:
        return None
    x = np.array([a for a, _ in ends] + [b for _, b in ends], dtype=float)
    y = np.array([b for _, b in ends] + [a for a, _ in ends], dtype=float)
    value = float(np.corrcoef(x, y)[0, 1])
    return value if math.isfinite(value) else None


def degree_table(network: BiologicalNetwork) -> pd.DataFrame:
    """Return degree, in/out-degree, weighted degree and degree rank per gene."""
    graph: Any = network.topology()
    loops = set(nx.nodes_with_selfloops(network.graph))
    nodes = sorted(graph)
    data: dict[str, Any] = {"gene": nodes, "degree": [graph.degree(n) for n in nodes]}
    if graph.is_directed():
        data["in_degree"] = [graph.in_degree(n) for n in nodes]
        data["out_degree"] = [graph.out_degree(n) for n in nodes]
    if network.weighted:
        data["weighted_degree"] = [float(graph.degree(n, weight="weight")) for n in nodes]
        if graph.is_directed():
            data["weighted_in_degree"] = [float(graph.in_degree(n, weight="weight")) for n in nodes]
            data["weighted_out_degree"] = [float(graph.out_degree(n, weight="weight")) for n in nodes]
    data["self_loop"] = [n in loops for n in nodes]
    frame = pd.DataFrame(data)
    frame["degree_rank"] = rank_descending(frame["degree"].astype(float)).astype("Int64")
    return frame.sort_values(["degree_rank", "gene"], ignore_index=True)


def degree_distribution(network: BiologicalNetwork) -> pd.DataFrame:
    """Return counts, fractions and P(K >= k) for every observed degree."""
    counts = Counter(d for _, d in network.topology().degree())
    total = sum(counts.values())
    degrees = sorted(counts)
    frame = pd.DataFrame({"degree": degrees, "count": [counts[d] for d in degrees]})
    frame["fraction"] = frame["count"] / total if total else 0.0
    frame["fraction_at_least"] = frame["fraction"][::-1].cumsum()[::-1]
    return frame
