"""Community detection on the undirected topology.

All algorithms receive the same undirected, loop-free projection, so their modularity
values are comparable. Nodes are relabelled with integers in sorted order first, because
set iteration over strings depends on Python's per-process hash seed.
"""

from __future__ import annotations

import math
import random
from collections.abc import Hashable, Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any

import networkx as nx
import numpy as np
import pandas as pd

from genenetwork.network_builder import BiologicalNetwork
from genenetwork.utils import AnalysisError, ConfigError, DependencyError

ALGORITHMS = ("louvain", "leiden", "greedy", "components")


@dataclass
class CommunityResult:
    """Module membership and quality measures."""

    algorithm: str
    membership: dict[str, int]
    modularity: float | None
    modules: pd.DataFrame
    parameters: dict[str, Any]
    stability: dict[str, Any] = field(default_factory=dict)
    notes: list[str] = field(default_factory=list)

    @property
    def communities(self) -> list[list[str]]:
        """Members of each module in module order."""
        groups: dict[int, list[str]] = {}
        for gene, module in self.membership.items():
            groups.setdefault(module, []).append(gene)
        return [sorted(groups[key]) for key in sorted(groups)]

    def membership_table(self) -> pd.DataFrame:
        """Return one row per gene."""
        return pd.DataFrame(
            sorted(self.membership.items(), key=lambda item: (item[1], item[0])),
            columns=["gene", "module"],
        )


def leiden_available() -> bool:
    """Return True when python-igraph can be imported."""
    try:
        import igraph  # noqa: F401
    except ImportError:
        return False
    return True


def modularity(
    graph: nx.Graph,
    communities: Sequence[set[Any]],
    weight: str | None = None,
    resolution: float = 1.0,
) -> float | None:
    """Newman modularity; None for a network without edges, where it is undefined."""
    if graph.number_of_edges() == 0:
        return None
    return float(nx.community.modularity(graph, communities, weight=weight, resolution=resolution))


def _leiden(graph: nx.Graph, weight: str | None, resolution: float, seed: int) -> list[set[int]]:
    try:
        import igraph
    except ImportError as exc:
        raise DependencyError(
            "The Leiden algorithm needs python-igraph: pip install 'genenetwork[leiden]'."
        ) from exc
    edges = sorted((min(u, v), max(u, v)) for u, v in graph.edges())
    converted = igraph.Graph(n=len(graph), edges=edges)
    weights = [graph[u][v][weight] for u, v in edges] if weight else None
    igraph.set_random_number_generator(random.Random(seed))
    try:
        partition = converted.community_leiden(
            objective_function="modularity",
            weights=weights,
            resolution=resolution,
            n_iterations=-1,
        )
    finally:
        igraph.set_random_number_generator(random)
    return [set(members) for members in partition]


def _partition(
    graph: nx.Graph, algorithm: str, weight: str | None, resolution: float, seed: int
) -> list[set[int]]:
    if graph.number_of_edges() == 0:
        return [{node} for node in graph]
    found: Any
    if algorithm == "louvain":
        found = nx.community.louvain_communities(graph, weight=weight, resolution=resolution, seed=seed)
    elif algorithm == "leiden":
        found = _leiden(graph, weight, resolution, seed)
    elif algorithm == "greedy":
        found = nx.community.greedy_modularity_communities(graph, weight=weight, resolution=resolution)
    else:
        found = nx.connected_components(graph)
    return [set(community) for community in found]


def detect_communities(
    network: BiologicalNetwork,
    algorithm: str = "louvain",
    resolution: float = 1.0,
    seed: int = 42,
    runs: int = 10,
) -> CommunityResult:
    """Detect modules and describe their quality.

    Louvain and Leiden are stochastic. They are repeated with seeds ``seed`` to
    ``seed + runs - 1``; the partition with the highest modularity is kept, and the mean
    adjusted Rand index between runs shows how stable the solution is.
    """
    if algorithm not in ALGORITHMS:
        raise ConfigError(f"Unknown algorithm {algorithm!r}. Choose from {', '.join(ALGORITHMS)}.")
    if not resolution > 0:
        raise ConfigError("resolution must be positive.")
    if runs < 1:
        raise ConfigError("runs must be at least 1.")
    original = network.undirected_topology()
    if not len(original):
        raise AnalysisError("The network has no nodes.")
    names = sorted(original)
    index = {name: i for i, name in enumerate(names)}
    weight = network.weight_key
    graph: nx.Graph = nx.Graph()
    graph.add_nodes_from(range(len(names)))
    graph.add_edges_from(
        sorted(
            (min(index[u], index[v]), max(index[u], index[v]), {"weight": d.get("weight", 1.0)})
            for u, v, d in original.edges(data=True)
        )
    )

    stochastic = algorithm in {"louvain", "leiden"}
    repeats = runs if stochastic else 1
    partitions = [_partition(graph, algorithm, weight, resolution, seed + i) for i in range(repeats)]
    scores = [modularity(graph, partition, weight, resolution) for partition in partitions]
    best = max(range(repeats), key=lambda i: (scores[i] or 0.0, -i))
    ordered = sorted(partitions[best], key=lambda c: (-len(c), min(c)))
    membership = {names[node]: k for k, members in enumerate(ordered, start=1) for node in members}
    membership = dict(sorted(membership.items()))

    stability: dict[str, Any] = {}
    if stochastic and repeats > 1:
        labels = [
            {node: k for k, community in enumerate(partition) for node in community}
            for partition in partitions
        ]
        pairs = [
            adjusted_rand_index(labels[i], labels[j]) for i in range(repeats) for j in range(i + 1, repeats)
        ]
        known = [score for score in scores if score is not None]
        stability = {
            "runs": repeats,
            "seeds": f"{seed}-{seed + repeats - 1}",
            "selected_seed": seed + best,
            "mean_pairwise_ari": float(np.mean(pairs)),
            "min_pairwise_ari": float(np.min(pairs)),
            "modularity_min": min(known, default=None),
            "modularity_max": max(known, default=None),
        }
    notes: list[str] = []
    if network.directed:
        notes.append("Edge direction was ignored for community detection.")
    if any(data.get("sign") == -1 for _, _, data in original.edges(data=True)):
        notes.append(
            "Negative edges were used by absolute strength, so a module can contain "
            "genes that change in opposite directions."
        )
    if graph.number_of_edges() == 0:
        notes.append("The network has no edges; every gene is its own module.")
    return CommunityResult(
        algorithm=algorithm,
        membership=membership,
        modularity=scores[best],
        modules=module_table(original, membership, weight),
        parameters={
            "algorithm": algorithm,
            "resolution": resolution if algorithm != "components" else None,
            "seed": seed if stochastic else None,
            "runs": repeats,
            "weight": weight,
        },
        stability=stability,
        notes=notes,
    )


def module_table(graph: nx.Graph, membership: Mapping[str, int], weight: str | None = None) -> pd.DataFrame:
    """Return size and intra/inter-module connectivity for each module."""
    groups: dict[int, set[str]] = {}
    for gene, module in membership.items():
        groups.setdefault(module, set()).add(gene)
    internal = dict.fromkeys(groups, 0)
    external = dict.fromkeys(groups, 0)
    internal_weight = dict.fromkeys(groups, 0.0)
    external_weight = dict.fromkeys(groups, 0.0)
    for u, v, data in graph.edges(data=True):
        a, b = membership[u], membership[v]
        value = float(data[weight]) if weight else 1.0
        if a == b:
            internal[a] += 1
            internal_weight[a] += value
        else:
            for module in (a, b):
                external[module] += 1
                external_weight[module] += value
    rows = []
    n = len(membership)
    for module in sorted(groups):
        size = len(groups[module])
        possible_in = size * (size - 1) / 2
        possible_out = size * (n - size)
        touching = internal[module] + external[module]
        row: dict[str, Any] = {
            "module": module,
            "size": size,
            "internal_edges": internal[module],
            "external_edges": external[module],
            "internal_density": internal[module] / possible_in if possible_in else math.nan,
            "external_density": external[module] / possible_out if possible_out else math.nan,
            "conductance": _conductance(internal[module], external[module], graph),
            "internal_edge_fraction": internal[module] / touching if touching else math.nan,
        }
        if weight:
            row["internal_weight"] = internal_weight[module]
            row["external_weight"] = external_weight[module]
        row["genes"] = ";".join(sorted(groups[module]))
        rows.append(row)
    return pd.DataFrame(rows)


def _conductance(internal: int, external: int, graph: nx.Graph) -> float:
    volume = 2 * internal + external
    smaller = min(volume, 2 * graph.number_of_edges() - volume)
    return external / smaller if smaller > 0 else math.nan


def _contingency(first: Mapping[Any, Hashable], second: Mapping[Any, Hashable]) -> tuple[np.ndarray, int]:
    if set(first) != set(second):
        raise AnalysisError("Partitions must cover the same nodes.")
    rows = {label: i for i, label in enumerate(dict.fromkeys(first.values()))}
    cols = {label: i for i, label in enumerate(dict.fromkeys(second.values()))}
    table = np.zeros((len(rows), len(cols)), dtype=np.int64)
    for node, label in first.items():
        table[rows[label], cols[second[node]]] += 1
    return table, len(first)


def adjusted_rand_index(first: Mapping[Any, Hashable], second: Mapping[Any, Hashable]) -> float:
    """Adjusted Rand index (Hubert and Arabie): 1 = identical, about 0 = chance level."""
    table, n = _contingency(first, second)

    def pairs(counts: np.ndarray) -> float:
        return float((counts * (counts - 1) / 2).sum())

    total = n * (n - 1) / 2
    if total == 0:
        return 1.0
    joint, a, b = pairs(table), pairs(table.sum(axis=1)), pairs(table.sum(axis=0))
    expected, maximum = a * b / total, (a + b) / 2
    return 1.0 if maximum == expected else (joint - expected) / (maximum - expected)


def normalized_mutual_information(first: Mapping[Any, Hashable], second: Mapping[Any, Hashable]) -> float:
    """Mutual information divided by the arithmetic mean of the two entropies."""
    table, n = _contingency(first, second)
    if n == 0:
        return 1.0
    joint = table / n
    a, b = joint.sum(axis=1), joint.sum(axis=0)

    def entropy(p: np.ndarray) -> float:
        return float(-(p[p > 0] * np.log(p[p > 0])).sum())

    mean = (entropy(a) + entropy(b)) / 2
    if mean == 0:
        return 1.0
    mask = joint > 0
    mutual = float((joint[mask] * np.log(joint[mask] / np.outer(a, b)[mask])).sum())
    return max(0.0, mutual / mean)
