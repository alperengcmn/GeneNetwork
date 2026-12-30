"""Computational perturbation simulations.

Removing a node from a graph is a statement about graph connectivity. It ignores dosage,
compensation, dynamics and cell viability, and is not a model of a gene knockout.
"""

from __future__ import annotations

from collections.abc import Sequence
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, field
from itertools import pairwise
from typing import Any

import networkx as nx
import numpy as np
import pandas as pd
from scipy.sparse import csr_array
from scipy.sparse.csgraph import connected_components

from genenetwork.centrality import betweenness
from genenetwork.network_builder import BiologicalNetwork
from genenetwork.utils import AnalysisError, ConfigError

STRATEGIES = ("random_nodes", "degree", "betweenness", "random_edges")
SIMULATION_LABEL = "computational perturbation simulation"


@dataclass
class RobustnessConfig:
    """Parameters of the removal simulations."""

    strategies: list[str] = field(default_factory=lambda: list(STRATEGIES))
    max_fraction: float = 1.0
    steps: int = 20
    replicates: int = 50
    recalculate: bool = True
    betweenness_samples: int | None = None

    def validate(self) -> None:
        """Raise :class:`ConfigError` for invalid values."""
        unknown = sorted(set(self.strategies) - set(STRATEGIES))
        if unknown or not self.strategies:
            raise ConfigError(
                f"Unknown robustness strategies: {', '.join(unknown) or '(none given)'}. "
                f"Choose from {', '.join(STRATEGIES)}."
            )
        if not 0 < self.max_fraction <= 1:
            raise ConfigError("max_fraction must be in (0, 1].")
        if self.steps < 1 or self.replicates < 1:
            raise ConfigError("steps and replicates must be at least 1.")


@dataclass
class RobustnessResult:
    """Robustness curves with one summary row per strategy."""

    curves: pd.DataFrame
    summary: pd.DataFrame
    parameters: dict[str, Any]
    notes: list[str] = field(default_factory=list)


class _Topology:
    """Array view of a graph for fast repeated component searches."""

    def __init__(self, graph: nx.Graph) -> None:
        self.nodes = sorted(graph)
        index = {node: i for i, node in enumerate(self.nodes)}
        pairs = sorted({(min(index[u], index[v]), max(index[u], index[v])) for u, v in graph.edges()})
        self.n = len(self.nodes)
        self.edges = np.array(pairs, dtype=np.int32).reshape(-1, 2)

    def measure(self, keep_nodes: np.ndarray, keep_edges: np.ndarray) -> dict[str, float]:
        """Describe what remains. Fractions refer to the original number of nodes."""
        edges = self.edges[keep_edges & keep_nodes[self.edges[:, 0]] & keep_nodes[self.edges[:, 1]]]
        remaining = int(keep_nodes.sum())
        if remaining:
            ones = np.ones(len(edges), dtype=np.int8)
            matrix = csr_array((ones, (edges[:, 0], edges[:, 1])), shape=(self.n, self.n))
            _, labels = connected_components(matrix, directed=False)
            sizes: np.ndarray = np.bincount(labels[keep_nodes])
            sizes = sizes[sizes > 0].astype(float)
        else:
            sizes = np.zeros(0)
        largest = float(sizes.max()) if len(sizes) else 0.0
        connected_pairs = float((sizes * (sizes - 1)).sum())
        all_pairs = remaining * (remaining - 1)
        return {
            "remaining_nodes": float(remaining),
            "remaining_edges": float(len(edges)),
            "components": float(len(sizes)),
            "lcc_size": largest,
            "lcc_fraction": largest / self.n,
            "lcc_fraction_of_remaining": largest / remaining if remaining else 0.0,
            "fragmentation": 1.0 - connected_pairs / all_pairs if all_pairs else 1.0,
        }


def _removal_counts(total: int, config: RobustnessConfig) -> list[int]:
    grid = np.linspace(0, config.max_fraction * total, config.steps + 1)
    return sorted({int(np.floor(value + 0.5)) for value in grid})


def _targeted_order(
    graph: nx.Graph, metric: str, counts: list[int], config: RobustnessConfig, distance: str | None,
    seed: int,
) -> list[str]:  # fmt: skip
    """Return the removal order; ties are broken by gene name."""

    def ranking(current: nx.Graph) -> list[str]:
        if metric == "degree":
            scores = {node: float(d) for node, d in current.degree()}
        else:
            scores = betweenness(current, distance, config.betweenness_samples, seed)
        return sorted(current, key=lambda node: (-float(f"{scores[node]:.12g}"), node))

    if not config.recalculate:
        return ranking(graph)
    order: list[str] = []
    current = graph.copy()
    for before, after in pairwise(counts):
        batch = ranking(current)[: after - before]
        order.extend(batch)
        current.remove_nodes_from(batch)
    return order


def _curve(topology: _Topology, order: np.ndarray, counts: list[int], edges: bool) -> list[dict[str, float]]:
    total = len(topology.edges) if edges else topology.n
    keep_nodes = np.ones(topology.n, dtype=bool)
    keep_edges = np.ones(len(topology.edges), dtype=bool)
    rows = []
    done = 0
    for count in counts:
        (keep_edges if edges else keep_nodes)[order[done:count]] = False
        done = count
        rows.append(
            {
                "removed": float(count),
                "removed_fraction": count / total if total else 0.0,
                **topology.measure(keep_nodes, keep_edges),
            }
        )
    return rows


def _random_replicate(args: tuple[_Topology, list[int], bool, list[int]]) -> list[dict[str, float]]:
    topology, counts, edges, entropy = args
    generator = np.random.default_rng(entropy)
    total = len(topology.edges) if edges else topology.n
    return _curve(topology, generator.permutation(total), counts, edges)


def robustness_analysis(
    network: BiologicalNetwork,
    config: RobustnessConfig | None = None,
    seed: int = 42,
    threads: int = 1,
) -> RobustnessResult:
    """Simulate node and edge removal and record how the network falls apart.

    Connectivity is weak (direction is ignored). With ``recalculate`` the target ranking is
    updated at every step of the removal grid. Random strategies are averaged over
    replicates, each with its own seed derived from ``seed``.
    """
    config = config or RobustnessConfig()
    config.validate()
    graph = network.undirected_topology()
    if graph.number_of_nodes() < 2:
        raise AnalysisError("Robustness analysis needs at least two nodes.")
    topology = _Topology(graph)
    notes = [
        "Results describe graph connectivity after simulated removal. They are not "
        "predictions of gene knockout phenotypes."
    ]
    frames: list[pd.DataFrame] = []
    for number, strategy in enumerate(STRATEGIES):
        if strategy not in config.strategies:
            continue
        edges = strategy == "random_edges"
        total = len(topology.edges) if edges else topology.n
        if edges and total == 0:
            notes.append("Random edge removal was skipped: the network has no edges.")
            continue
        counts = _removal_counts(total, config)
        if strategy.startswith("random"):
            jobs = [(topology, counts, edges, [seed, number, i]) for i in range(config.replicates)]
            if threads > 1:
                with ProcessPoolExecutor(max_workers=threads) as pool:
                    runs = list(pool.map(_random_replicate, jobs, chunksize=8))
            else:
                runs = [_random_replicate(job) for job in jobs]
            stacked = np.array([[list(row.values()) for row in run] for run in runs])
            frame = pd.DataFrame(stacked.mean(axis=0), columns=list(runs[0][0]))
            lcc = stacked[:, :, list(runs[0][0]).index("lcc_fraction")]
            frame["lcc_fraction_sd"] = lcc.std(axis=0, ddof=1) if len(runs) > 1 else np.nan
            frame["lcc_fraction_low"] = np.percentile(lcc, 2.5, axis=0)
            frame["lcc_fraction_high"] = np.percentile(lcc, 97.5, axis=0)
        else:
            order = _targeted_order(graph, strategy, counts, config, network.distance_key, seed)
            index = {node: i for i, node in enumerate(topology.nodes)}
            positions = np.array([index[node] for node in order], dtype=np.int64)
            frame = pd.DataFrame(_curve(topology, positions, counts, edges=False))
        frame.insert(0, "strategy", strategy)
        frames.append(frame)
    if not frames:
        raise AnalysisError("No robustness strategy could be run on this network.")
    curves = pd.concat(frames, ignore_index=True)
    summary = pd.DataFrame([_summarise(name, part) for name, part in curves.groupby("strategy", sort=False)])
    return RobustnessResult(
        curves,
        summary,
        {
            "label": SIMULATION_LABEL,
            "strategies": [s for s in STRATEGIES if s in config.strategies],
            "max_fraction": config.max_fraction,
            "steps": config.steps,
            "replicates": config.replicates,
            "recalculate": config.recalculate,
            "betweenness_samples": config.betweenness_samples,
            "seed": seed,
        },
        notes,
    )


def _summarise(strategy: Any, curve: pd.DataFrame) -> dict[str, Any]:
    x = curve["removed_fraction"].to_numpy()
    y = curve["lcc_fraction"].to_numpy()
    span = x[-1] - x[0]
    halved = curve.loc[y <= y[0] / 2, "removed_fraction"]
    return {
        "strategy": strategy,
        "initial_lcc_fraction": float(y[0]),
        "robustness_index": float(np.trapezoid(y, x) / span) if span else float(y[0]),
        "fraction_removed_to_halve_lcc": float(halved.iloc[0]) if len(halved) else None,
        "final_lcc_fraction": float(y[-1]),
    }


def simulate_removal(network: BiologicalNetwork, genes: Sequence[str]) -> dict[str, Any]:
    """Remove a named set of genes at once and compare connectivity before and after."""
    graph = network.undirected_topology()
    unknown = sorted(set(genes) - set(graph))
    if unknown:
        raise AnalysisError(f"Genes not in the network: {', '.join(unknown)}.")
    if not genes:
        raise AnalysisError("No genes were given.")
    topology = _Topology(graph)
    keep = np.array([node not in set(genes) for node in topology.nodes])
    everything = np.ones(len(topology.edges), dtype=bool)
    before = topology.measure(np.ones(topology.n, dtype=bool), everything)
    after = topology.measure(keep, everything)
    return {
        "label": SIMULATION_LABEL,
        "removed_genes": sorted(set(genes)),
        "before": before,
        "after": after,
        "lcc_change": after["lcc_size"] - before["lcc_size"],
    }
