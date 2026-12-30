"""Scientific figures.

Every function returns a Matplotlib figure and never changes global state. Network layouts
are deterministic. Node positions carry no quantitative meaning: they only place connected
genes near each other, which each network figure states.
"""

from __future__ import annotations

import math
from collections.abc import Callable, Mapping, Sequence
from pathlib import Path
from typing import Any

import matplotlib as mpl
import networkx as nx
import numpy as np
import pandas as pd
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, Patch
from matplotlib.ticker import MaxNLocator
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.spatial.distance import squareform

from genenetwork.centrality import CentralityResult
from genenetwork.coexpression import CoexpressionResult
from genenetwork.communities import CommunityResult
from genenetwork.comparison import ComparisonResult
from genenetwork.enrichment import EnrichmentResult
from genenetwork.hubs import HubResult
from genenetwork.network_builder import BiologicalNetwork, undirected_projection
from genenetwork.robustness import RobustnessResult
from genenetwork.statistics import component_order, degree_distribution
from genenetwork.utils import AnalysisError, DependencyError

INK, MUTED, GRID, SURFACE = "#191919", "#666666", "#e4e4e4", "#ffffff"
NEUTRAL, EDGE = "#b8bec6", "#a3aab3"
#: Categorical colours in fixed order; adjacent pairs are separable with colour blindness.
CATEGORICAL = (
    "#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647",
)  # fmt: skip
MARKERS = ("o", "s", "^", "D", "v", "P", "X", "h")
SEQUENTIAL = LinearSegmentedColormap.from_list(
    "genenetwork_blue", ["#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"]
)
DIVERGING = LinearSegmentedColormap.from_list(
    "genenetwork_diverging", ["#0f4a96", "#338ced", "#efefef", "#ec4647", "#9c1c20"]
)
EVIDENCE_STYLE: dict[str, tuple[str, Any]] = {
    "experimental": (CATEGORICAL[0], "-"),
    "database": (CATEGORICAL[2], "-"),
    "predicted": (CATEGORICAL[1], "--"),
    "correlation": (CATEGORICAL[6], ":"),
    "unspecified": (NEUTRAL, "-"),
}
STRATEGY_STYLE = {
    "random_nodes": ("Random nodes", CATEGORICAL[0], "-"),
    "degree": ("Highest degree first", CATEGORICAL[1], "--"),
    "betweenness": ("Highest betweenness first", CATEGORICAL[2], "-."),
    "random_edges": ("Random edges", CATEGORICAL[6], ":"),
}
METRIC_NAMES = {
    "degree": "Degree", "betweenness": "Betweenness", "closeness": "Closeness",
    "eigenvector": "Eigenvector", "pagerank": "PageRank", "harmonic": "Harmonic",
    "k_core": "k-core",
}  # fmt: skip
LAYOUT_NOTE = "Node positions show connections only; distances are not measurements."
MAX_DRAWN_NODES = 2000
MAX_LABELS = 60
_STYLE: Any = {
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.titlesize": 11,
    "axes.titleweight": "bold",
    "axes.titlelocation": "left",
    "axes.labelsize": 9,
    "axes.labelcolor": INK,
    "axes.edgecolor": "#9a9a9a",
    "axes.linewidth": 0.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.axisbelow": True,
    "text.color": INK,
    "xtick.color": MUTED,
    "ytick.color": MUTED,
    "grid.color": GRID,
    "grid.linewidth": 0.8,
    "legend.frameon": False,
    "legend.fontsize": 8,
    "figure.facecolor": SURFACE,
    "axes.facecolor": SURFACE,
    "svg.hashsalt": "genenetwork",
}

Positions = dict[str, tuple[float, float]]


def _styled(function: Callable[..., Figure]) -> Callable[..., Figure]:
    def wrapper(*args: Any, **kwargs: Any) -> Figure:
        with mpl.rc_context(_STYLE):
            return function(*args, **kwargs)

    wrapper.__name__ = function.__name__
    wrapper.__doc__ = function.__doc__
    return wrapper


def save_figure(
    figure: Figure, directory: Path, name: str, formats: Sequence[str] = ("png", "svg"), dpi: int = 300
) -> list[Path]:
    """Write a figure without timestamps, so repeated runs give identical files."""
    directory.mkdir(parents=True, exist_ok=True)
    paths = []
    for extension in formats:
        path = directory / f"{name}.{extension}"
        metadata: dict[str, Any] = {"Date": None} if extension == "svg" else {"Software": None}
        with mpl.rc_context(_STYLE):
            figure.savefig(path, dpi=dpi, bbox_inches="tight", metadata=metadata)
        paths.append(path)
    return paths


def network_layout(graph: nx.Graph, seed: int = 42) -> Positions:
    """Return deterministic positions.

    Each component is laid out on its own (Kamada-Kawai up to 80 nodes, seeded
    force-directed above) and the components are packed in rows by size, so unconnected
    groups never overlap. Isolated genes form a grid at the bottom. Networks above
    ``MAX_DRAWN_NODES`` get no layout, because no figure of them would be readable.
    """
    if not len(graph) or len(graph) > MAX_DRAWN_NODES:
        return {}  # nothing to place, or refused later with an explanation
    simple = undirected_projection(graph)
    components = component_order(simple)
    boxes: list[tuple[dict[str, np.ndarray], float]] = []
    singles = [min(c) for c in components if len(c) == 1]
    for members in components:
        if len(members) == 1:
            continue
        names = sorted(members)
        part: nx.Graph = nx.Graph()
        part.add_nodes_from(range(len(names)))
        index = {name: i for i, name in enumerate(names)}
        part.add_edges_from(
            sorted(
                (min(index[u], index[v]), max(index[u], index[v]))
                for u, v in simple.subgraph(members).edges()
                if u != v
            )
        )
        if len(names) <= 80:
            raw = nx.kamada_kawai_layout(part)
        else:
            raw = nx.spring_layout(part, seed=seed, iterations=200, k=2.2 / math.sqrt(len(names)))
        points = np.array([raw[i] for i in range(len(names))], dtype=float)
        points -= points.min(axis=0)
        points /= max(float(points.max()), 1e-9)
        side = math.sqrt(len(names))
        boxes.append(({name: points[i] * side for i, name in enumerate(names)}, side))
    total = sum((side + 1) ** 2 for _, side in boxes)
    width = max([math.sqrt(total) * 1.35, *(side for _, side in boxes)]) if boxes else 8.0
    positions: Positions = {}
    x = y = row_height = 0.0
    for placed, side in boxes:
        if x > 0 and x + side > width:
            x, y, row_height = 0.0, y - row_height - 1.0, 0.0
        for name, point in placed.items():
            positions[name] = (x + float(point[0]), y - side + float(point[1]))
        x += side + 1.0
        row_height = max(row_height, side)
    y -= row_height + 1.0
    step = max(width / 14, 0.9)
    per_row = max(int(width / step), 1)
    for i, name in enumerate(singles):
        positions[name] = ((i % per_row) * step, y - (i // per_row) * step * 0.7)
    return positions


def _scaled(values: Any, low: float, high: float) -> np.ndarray:
    data = np.asarray(values, dtype=float)
    if not data.size or np.ptp(data) < 1e-12:
        return np.full(data.shape, (low + high) / 2)
    return np.asarray(low + (high - low) * (data - data.min()) / np.ptp(data))


def _draw_edges(
    axes: Any, graph: nx.Graph, positions: Positions, colors: Sequence[str], widths: Sequence[float],
    styles: Sequence[str], sizes: Mapping[str, float], alpha: float = 0.75,
) -> bool:  # fmt: skip
    """Draw edges; return False when arrowheads were left out in a very dense network."""
    edges = list(graph.edges())
    arrows = graph.is_directed() and len(edges) <= 1500
    if not arrows:
        axes.add_collection(
            LineCollection(
                [[positions[u], positions[v]] for u, v in edges],
                colors=list(colors), linewidths=list(widths), linestyles=list(styles),
                alpha=alpha, zorder=1,
            )
        )  # fmt: skip
        return not graph.is_directed()
    for (u, v), color, width, style in zip(edges, colors, widths, styles, strict=True):
        curved = graph.has_edge(v, u)
        axes.add_patch(
            FancyArrowPatch(
                positions[u], positions[v], arrowstyle="-|>", mutation_scale=9,
                connectionstyle="arc3,rad=0.12" if curved else "arc3",
                shrinkA=math.sqrt(sizes[u]) / 2, shrinkB=math.sqrt(sizes[v]) / 2 + 1,
                color=color, linewidth=width, linestyle=style, alpha=alpha, zorder=1,
            )
        )  # fmt: skip
    return True


def _label_nodes(
    axes: Any,
    positions: Positions,
    genes: Sequence[str],
    sizes: Mapping[str, float],
    fontsize: float,
    graph: nx.Graph | None = None,
) -> None:
    """Label genes, choosing for each the free side with the least overlap.

    With a directed ``graph`` the arrowheads are kept clear of labels as well.
    """
    if not genes:
        return
    axes.set_aspect("equal")
    axes.margins(0.05)
    axes.autoscale_view()
    axes.set(xlim=axes.get_xlim(), ylim=axes.get_ylim())
    figure = axes.figure
    canvas: Any = FigureCanvasAgg(figure)
    canvas.draw()
    renderer = canvas.get_renderer()
    scale = figure.dpi / 72
    centres = axes.transData.transform([positions[gene] for gene in sizes])
    radii = np.sqrt(np.array(list(sizes.values()))) / 2 * scale
    nodes = np.column_stack(
        [centres[:, 0] - radii, centres[:, 1] - radii, centres[:, 0] + radii, centres[:, 1] + radii]
    )
    if graph is not None and graph.is_directed():
        place = {gene: i for i, gene in enumerate(sizes)}
        ends = np.array([(place[u], place[v]) for u, v in graph.edges()]).reshape(-1, 2)
        vector = centres[ends[:, 0]] - centres[ends[:, 1]]
        length = np.maximum(np.hypot(vector[:, 0], vector[:, 1]), 1e-9)
        reach = radii[ends[:, 1]] + 5 * scale
        tips = centres[ends[:, 1]] + vector / length[:, None] * reach[:, None]
        nodes = np.vstack([nodes, np.column_stack([tips - 5 * scale, tips + 5 * scale])])
    taken = np.empty((0, 4))
    for gene in genes:
        gap = math.sqrt(sizes[gene]) / 2 + 1.5
        options = (
            (0, gap, "center", "bottom"), (0, -gap, "center", "top"),
            (gap, 0, "left", "center"), (-gap, 0, "right", "center"),
            (gap * 0.75, gap * 0.75, "left", "bottom"), (-gap * 0.75, gap * 0.75, "right", "bottom"),
            (gap * 0.75, -gap * 0.75, "left", "top"), (-gap * 0.75, -gap * 0.75, "right", "top"),
        )  # fmt: skip
        text = axes.annotate(
            gene, positions[gene], textcoords="offset points", xytext=(0, 0), fontsize=fontsize,
            color=INK, zorder=5,
            bbox={"facecolor": SURFACE, "alpha": 0.7, "edgecolor": "none", "pad": 0.4},
        )  # fmt: skip
        best: tuple[float, int, Any] | None = None
        for rank, (dx, dy, horizontal, vertical) in enumerate(options):
            text.set(position=(dx, dy), ha=horizontal, va=vertical)
            box = np.array(text.get_window_extent(renderer).extents)
            cost = 3 * _overlap_area(box, taken) + _overlap_area(box, nodes)
            if best is None or cost < best[0] - 1e-9:
                best = (cost, rank, box)
            if cost == 0:
                break
        assert best is not None
        dx, dy, horizontal, vertical = options[best[1]]
        text.set(position=(dx, dy), ha=horizontal, va=vertical)
        taken = np.vstack([taken, best[2]])


def _overlap_area(box: np.ndarray, others: np.ndarray) -> float:
    """Total area shared by one rectangle and a list of rectangles (x0, y0, x1, y1)."""
    width = np.minimum(box[2], others[:, 2]) - np.maximum(box[0], others[:, 0])
    height = np.minimum(box[3], others[:, 3]) - np.maximum(box[1], others[:, 1])
    return float((np.clip(width, 0, None) * np.clip(height, 0, None)).sum())


def _finish_network(figure: Figure, axes: Any, title: str, notes: Sequence[str]) -> None:
    axes.set_title(title)
    axes.set_aspect("equal")
    axes.margins(0.05)
    axes.set_axis_off()
    figure.text(0.01, 0.005, " ".join([*notes, LAYOUT_NOTE]), fontsize=7, color=MUTED, ha="left", va="bottom")


def _require_drawable(graph: nx.Graph) -> None:
    if not len(graph):
        raise AnalysisError("There are no nodes to draw.")
    if len(graph) > MAX_DRAWN_NODES:
        raise AnalysisError(
            f"{len(graph)} nodes are too many for a readable network figure "
            f"(limit {MAX_DRAWN_NODES}). Filter the network or export it to Cytoscape."
        )


def _top_labels(graph: Any, limit: int = MAX_LABELS) -> tuple[list[str], list[str]]:
    genes = sorted(graph, key=lambda n: (-graph.degree(n), n))
    if len(genes) <= limit:
        return genes, []
    return genes[:limit], [f"Labels: the {limit} genes with the highest degree of {len(genes)}."]


def _node_sizes(graph: nx.Graph) -> dict[str, float]:
    base = float(np.interp(len(graph), [10, 100, 1000], [260, 110, 14]))
    scaled = _scaled([math.sqrt(graph.degree(n)) for n in graph], 0.45 * base, 1.9 * base)
    return dict(zip(graph, (float(s) for s in scaled), strict=True))


def _width_legend(graph: nx.Graph) -> list[Any]:
    weights = [d["weight"] for _, _, d in graph.edges(data=True) if "weight" in d]
    if not weights or max(weights) - min(weights) < 1e-12:
        return []
    return [
        Line2D([], [], color=EDGE, linewidth=0.6, label=f"weight {min(weights):.2g}"),
        Line2D([], [], color=EDGE, linewidth=3.0, label=f"weight {max(weights):.2g}"),
    ]


def _edge_widths(graph: nx.Graph) -> list[float]:
    weights = [d.get("weight", 1.0) for _, _, d in graph.edges(data=True)]
    if not weights or max(weights) - min(weights) < 1e-12:
        return [1.1] * len(weights)
    return [float(w) for w in _scaled(weights, 0.6, 3.0)]


def _legend_below(axes: Any, handles: Sequence[Any], columns: int = 5) -> None:
    if handles:
        axes.legend(
            handles=list(handles), loc="upper center", bbox_to_anchor=(0.5, 0.0), ncols=columns,
            handlelength=2.2,
        )  # fmt: skip


@_styled
def plot_network(network: BiologicalNetwork, positions: Positions) -> Figure:
    """Full network. Node size follows degree, edge width weight, edge colour sign."""
    graph = network.topology()
    _require_drawable(graph)
    figure = Figure(figsize=(9, 7.5))
    axes = figure.subplots()
    sizes = _node_sizes(graph)
    signs = [int(d.get("sign", 0)) for _, _, d in graph.edges(data=True)]
    look: dict[int, tuple[str, Any]] = {1: (CATEGORICAL[0], "-"), -1: (CATEGORICAL[7], "--"), 0: (EDGE, "-")}
    drawn = _draw_edges(
        axes, graph, positions, [look[s][0] for s in signs], _edge_widths(graph),
        [look[s][1] for s in signs], sizes,
    )  # fmt: skip
    axes.scatter(
        [positions[n][0] for n in graph], [positions[n][1] for n in graph],
        s=[sizes[n] for n in graph], color="#4a5563", edgecolors=SURFACE, linewidths=1.2, zorder=3,
    )  # fmt: skip
    labels, notes = _top_labels(graph)
    _label_nodes(axes, positions, labels, sizes, 7 if len(graph) <= 60 else 6, graph)
    if network.self_loops:
        notes.append(f"Self-interactions not drawn: {network.self_loops}.")
    if not drawn:
        notes.append("Arrowheads are omitted because of the number of edges.")
    names = {1: "positive / activating", -1: "negative / repressing", 0: "no sign given"}
    handles: list[Any] = []
    if any(signs):
        handles = [
            Line2D([], [], color=look[s][0], linestyle=look[s][1], linewidth=1.8, label=names[s])
            for s in (1, -1, 0)
            if s in signs
        ]
    _legend_below(axes, handles + _width_legend(graph))
    kind = "directed" if graph.is_directed() else "undirected"
    title = f"{network.name}: {len(graph)} genes, {graph.number_of_edges()} {kind} edges"
    _finish_network(figure, axes, title, notes)
    return figure


@_styled
def plot_hub_network(network: BiologicalNetwork, hubs: HubResult, positions: Positions) -> Figure:
    """Hub candidates with their direct neighbours."""
    full = network.topology()
    chosen = hubs.candidates
    if chosen.empty:
        raise AnalysisError("There are no hub candidates to draw.")
    _require_drawable(full)
    names = list(chosen["gene"])
    around = set(names)
    for gene in names:
        around.update(nx.all_neighbors(full, gene))
    graph: nx.Graph = nx.DiGraph() if full.is_directed() else nx.Graph()
    graph.add_nodes_from(sorted(around))
    hub_set = set(names)
    graph.add_edges_from((u, v, d) for u, v, d in full.edges(data=True) if u in hub_set or v in hub_set)
    _require_drawable(graph)
    figure = Figure(figsize=(9, 7.5))
    axes = figure.subplots()
    score = dict(zip(chosen["gene"], chosen["hub_score"], strict=True))
    hub_sizes = dict(zip(names, _scaled([score[n] for n in names], 200, 520), strict=True))
    sizes = {n: float(hub_sizes.get(n, 45.0)) for n in graph}
    between = [u in hub_set and v in hub_set for u, v in graph.edges()]
    _draw_edges(
        axes, graph, positions, ["#5b6470" if b else "#cfd4da" for b in between],
        _edge_widths(graph), ["-"] * len(between), sizes, alpha=0.9,
    )  # fmt: skip
    for group, color, marker in (
        ([n for n in graph if n not in hub_set], NEUTRAL, "o"),
        (names, CATEGORICAL[1], "o"),
    ):
        axes.scatter(
            [positions[n][0] for n in group], [positions[n][1] for n in group],
            s=[sizes[n] for n in group], color=color, marker=marker, edgecolors=SURFACE,
            linewidths=1.2, zorder=4 if group is names else 3,
        )  # fmt: skip
    _label_nodes(axes, positions, names, sizes, 8.5, graph)
    _legend_below(
        axes,
        [
            Line2D([], [], marker="o", linestyle="", color=CATEGORICAL[1], markersize=10,
                   label="hub candidate (size: hub score)"),
            Line2D([], [], marker="o", linestyle="", color=NEUTRAL, markersize=6,
                   label="direct neighbour"),
            Line2D([], [], color="#5b6470", linewidth=1.8, label="edge between hub candidates"),
        ],
    )  # fmt: skip
    note = "Hub candidates are computational and do not establish biological importance."
    _finish_network(figure, axes, f"{len(names)} hub candidates and their neighbours", [note])
    return figure


@_styled
def plot_degree_distribution(network: BiologicalNetwork) -> Figure:
    """Degree histogram and complementary cumulative distribution."""
    table = degree_distribution(network)
    figure = Figure(figsize=(9, 3.6), layout="constrained")
    left, right = figure.subplots(1, 2)
    left.bar(table["degree"], table["count"], width=0.8, color=CATEGORICAL[0])
    left.set(xlabel="Degree k", ylabel="Number of genes")
    left.set_title("Degree distribution")
    left.xaxis.set_major_locator(MaxNLocator(integer=True))
    left.yaxis.set_major_locator(MaxNLocator(integer=True))
    left.grid(axis="y")
    positive = table[table["degree"] > 0]
    right.plot(
        positive["degree"], positive["fraction_at_least"], color=CATEGORICAL[0], linewidth=2,
        marker="o", markersize=5.5, markeredgecolor=SURFACE,
    )  # fmt: skip
    if len(positive) > 1:
        right.set_xscale("log")
        right.set_yscale("log")
    right.set(xlabel="Degree k (log scale)", ylabel="P(K ≥ k) (log scale)")
    right.set_title("Cumulative distribution")
    right.grid()
    return figure


def _annotated_heatmap(axes: Any, data: pd.DataFrame, cmap: Any, low: float, high: float) -> Any:
    import seaborn as sns

    sns.heatmap(
        data, ax=axes, cmap=cmap, vmin=low, vmax=high, annot=True, fmt=".2f", linewidths=1.5,
        linecolor=SURFACE, annot_kws={"fontsize": 7}, cbar_kws={"shrink": 0.7},
    )  # fmt: skip
    axes.set(xlabel="", ylabel="")
    axes.tick_params(axis="y", rotation=0, length=0)
    axes.tick_params(axis="x", rotation=40, length=0)
    for label in axes.get_xticklabels():
        label.set_ha("right")
    axes.set_facecolor("#dddddd")


@_styled
def plot_centrality(result: CentralityResult, hubs: HubResult | None = None, top: int = 15) -> Figure:
    """Rank agreement between metrics, and percentiles of the leading genes."""
    names = [m for m in result.metrics if result.table[m].notna().any()]
    if not names:
        raise AnalysisError("There is no centrality to compare.")
    values = result.table.set_index("gene")[names]
    figure = Figure(figsize=(11, 5.2), layout="constrained")
    left, right = figure.subplots(1, 2, width_ratios=[1, 1.15])
    label = {name: METRIC_NAMES[name] for name in names}
    with np.errstate(invalid="ignore", divide="ignore"):
        agreement = values.corr(method="spearman").rename(index=label, columns=label)
    _annotated_heatmap(left, agreement, DIVERGING, -1, 1)
    left.set_title("Spearman correlation between metrics")
    percentile = (values.rank(method="average") - 1) / max(len(values) - 1, 1)
    if hubs is not None:
        order = list(hubs.table["gene"].head(top))
    else:
        order = list(percentile.mean(axis=1).sort_values(ascending=False, kind="stable").index[:top])
    _annotated_heatmap(right, percentile.loc[order].rename(columns=label), SEQUENTIAL, 0, 1)
    right.set_title(f"Percentile of the {len(order)} leading genes")
    return figure


@_styled
def plot_communities(network: BiologicalNetwork, result: CommunityResult, positions: Positions) -> Figure:
    """Network coloured by module, with module numbers and marker shapes as second code."""
    graph = network.undirected_topology()
    _require_drawable(graph)
    figure = Figure(figsize=(9, 7.5))
    axes = figure.subplots()
    sizes = _node_sizes(graph)
    member = result.membership
    groups = [group for group in result.communities if len(group) > 1]
    shown = groups[: len(CATEGORICAL)]
    look: dict[str, tuple[str, str]] = {}
    for i, group in enumerate(shown):
        for gene in group:
            look[gene] = (CATEGORICAL[i], MARKERS[i])
    edges = list(graph.edges())
    inside = [member[u] == member[v] for u, v in edges]
    colors = [
        look.get(u, (NEUTRAL, "o"))[0] if same else "#c9ced4"
        for (u, _), same in zip(edges, inside, strict=True)
    ]
    _draw_edges(
        axes, graph, positions, colors,
        _edge_widths(graph), ["-" if same else ":" for same in inside], sizes, alpha=0.6,
    )  # fmt: skip
    rest = [n for n in graph if n not in look]
    for i, group in enumerate(shown):
        axes.scatter(
            [positions[n][0] for n in group], [positions[n][1] for n in group],
            s=[sizes[n] for n in group], color=CATEGORICAL[i], marker=MARKERS[i],
            edgecolors=SURFACE, linewidths=1.2, zorder=3,
        )  # fmt: skip
    axes.scatter(
        [positions[n][0] for n in rest], [positions[n][1] for n in rest],
        s=[sizes[n] for n in rest], color=NEUTRAL, edgecolors=SURFACE, linewidths=1.2, zorder=3,
    )  # fmt: skip
    labels, notes = _top_labels(graph)
    _label_nodes(axes, positions, labels, sizes, 7 if len(graph) <= 60 else 6, graph)
    handles: list[Any] = [
        Line2D([], [], marker=MARKERS[i], linestyle="", color=CATEGORICAL[i], markersize=8,
               label=f"Module {member[group[0]]} (n={len(group)})")
        for i, group in enumerate(shown)
    ]  # fmt: skip
    if rest:
        handles.append(
            Line2D([], [], marker="o", linestyle="", color=NEUTRAL, markersize=8,
                   label=f"other or single genes (n={len(rest)})")
        )  # fmt: skip
    _legend_below(axes, handles)
    quality = f"Q = {result.modularity:.3f}" if result.modularity is not None else "Q undefined"
    notes.append("Module numbers rank size; they carry no biological meaning.")
    _finish_network(figure, axes, f"{len(result.communities)} modules ({result.algorithm}, {quality})", notes)
    return figure


def modularity_contributions(network: BiologicalNetwork, result: CommunityResult) -> pd.DataFrame:
    """Split modularity into one term per module; the terms add up to Q."""
    graph: Any = network.undirected_topology()
    weight = network.weight_key
    total = graph.size(weight=weight)
    gamma = float(result.parameters.get("resolution") or 1.0)
    rows = []
    for number, group in enumerate(result.communities, start=1):
        internal = graph.subgraph(group).size(weight=weight)
        volume = sum(d for _, d in graph.degree(group, weight=weight))
        value = internal / total - gamma * (volume / (2 * total)) ** 2 if total else math.nan
        rows.append({"module": number, "size": len(group), "contribution": value})
    return pd.DataFrame(rows)


@_styled
def plot_modularity(network: BiologicalNetwork, result: CommunityResult, top: int = 15) -> Figure:
    """Adjacency matrix ordered by module, and each module's share of modularity."""
    if result.modularity is None:
        raise AnalysisError("Modularity is undefined for a network without edges.")
    graph: Any = network.undirected_topology()
    _require_drawable(graph)
    groups = result.communities
    order = [gene for group in groups for gene in sorted(group, key=lambda n: (-graph.degree(n), n))]
    index = {gene: i for i, gene in enumerate(order)}
    points = np.array([(index[u], index[v]) for u, v in graph.edges()]).reshape(-1, 2)
    figure = Figure(figsize=(10, 4.8), layout="constrained")
    left, right = figure.subplots(1, 2, width_ratios=[1, 1])
    same = np.array([result.membership[u] == result.membership[v] for u, v in graph.edges()])
    n = len(order)
    matrix = np.zeros((n, n))
    for (i, j), inside in zip(points, same, strict=True):
        matrix[i, j] = matrix[j, i] = 1 if inside else 2
    from matplotlib.colors import ListedColormap

    left.imshow(
        matrix, cmap=ListedColormap(["#f6f7f8", CATEGORICAL[0], CATEGORICAL[1]]), vmin=0, vmax=2,
        interpolation="nearest",
    )  # fmt: skip
    start = 0
    ticks, names = [], []
    for number, group in enumerate(groups, start=1):
        if len(group) > 1:
            left.plot(
                [start - 0.5, start + len(group) - 0.5, start + len(group) - 0.5, start - 0.5, start - 0.5],
                [start - 0.5, start - 0.5, start + len(group) - 0.5, start + len(group) - 0.5, start - 0.5],
                color=INK, linewidth=0.8,
            )  # fmt: skip
            if len(group) >= n / 40:
                ticks.append(start + (len(group) - 1) / 2)
                names.append(f"M{number}")
        start += len(group)
    left.set_xticks(ticks, names)
    left.set_yticks(ticks, names)
    left.tick_params(length=0)
    left.set_title("Adjacency matrix ordered by module")
    left.legend(
        handles=[
            Patch(color=CATEGORICAL[0], label="edge within a module"),
            Patch(color=CATEGORICAL[1], label="edge between modules"),
        ],
        loc="upper center", bbox_to_anchor=(0.5, -0.07), ncols=2,
    )  # fmt: skip
    parts = modularity_contributions(network, result)
    shown = parts[parts["size"] > 1].head(top)
    y = np.arange(len(shown))
    right.barh(y, shown["contribution"], height=0.6, color=CATEGORICAL[0])
    right.set_yticks(y, [f"M{m} (n={s})" for m, s in zip(shown["module"], shown["size"], strict=True)])
    right.invert_yaxis()
    right.axvline(0, color="#9a9a9a", linewidth=0.8)
    right.grid(axis="x")
    right.set_xlabel("Contribution to modularity")
    right.set_title(f"Modularity Q = {result.modularity:.3f}")
    return figure


@_styled
def plot_coexpression_heatmap(result: CoexpressionResult, limit: int = 60) -> Figure:
    """Clustered correlation matrix; the most connected genes when there are too many."""
    counts = pd.concat([result.significant["gene_a"], result.significant["gene_b"]]).value_counts()
    genes = sorted(result.genes, key=lambda g: (-int(counts.get(g, 0)), g))
    note = "Correlation does not show direct interaction or causality."
    if len(genes) > limit:
        note = f"The {limit} genes with most associations of {len(genes)}. " + note
        genes = genes[:limit]
    genes = sorted(genes)
    matrix = result.correlation.loc[genes, genes]
    if len(genes) > 2:
        distance = 1 - matrix.fillna(0).to_numpy()
        distance = (distance + distance.T) / 2
        np.fill_diagonal(distance, 0)
        tree = linkage(squareform(np.clip(distance, 0, 2), checks=False), "average")
        matrix = matrix.iloc[leaves_list(tree), leaves_list(tree)]
    side = float(np.clip(0.17 * len(genes) + 2, 5, 11))
    figure = Figure(figsize=(side + 1, side), layout="constrained")
    axes = figure.subplots()
    axes.set_facecolor("#cccccc")
    image = axes.imshow(
        np.ma.masked_invalid(matrix.to_numpy(dtype=float)), cmap=DIVERGING, vmin=-1, vmax=1,
        interpolation="nearest",
    )  # fmt: skip
    axes.set_xticks(range(len(genes)), list(matrix.columns), rotation=90, fontsize=6.5)
    axes.set_yticks(range(len(genes)), list(matrix.index), fontsize=6.5)
    axes.tick_params(length=0)
    for spine in axes.spines.values():
        spine.set_visible(False)
    axes.set_title(f"Co-expression ({result.config.method}, {result.samples} samples)")
    axes.set_xlabel(note, fontsize=7, color=MUTED)
    figure.colorbar(image, ax=axes, shrink=0.6, label="Correlation")
    return figure


@_styled
def plot_correlation_distribution(result: CoexpressionResult) -> Figure:
    """Histogram of all tested correlations with the chosen threshold."""
    figure = Figure(figsize=(7.5, 4), layout="constrained")
    axes = figure.subplots()
    bins: Any = np.linspace(-1, 1, 51).tolist()
    significant = result.significant["correlation"].to_numpy(dtype=float)
    axes.hist(result.all_correlations, bins=bins, color=NEUTRAL, rwidth=0.9, label="all tested pairs")
    axes.hist(significant, bins=bins, color=CATEGORICAL[0], rwidth=0.9, label="in the network")
    axes.set_yscale("symlog", linthresh=1)
    axes.set_ylim(bottom=0)
    top = axes.get_ylim()[1]
    if result.config.threshold > 0:
        for value in (-result.config.threshold, result.config.threshold):
            axes.axvline(value, color=MUTED, linewidth=1.5, linestyle=(0, (6, 4)))
        axes.annotate(
            f"|r| ≥ {result.config.threshold:g}", (result.config.threshold, top), xytext=(4, -4),
            textcoords="offset points", fontsize=8, color=MUTED, va="top",
        )  # fmt: skip
    axes.set(xlabel=f"{result.config.method.capitalize()} correlation", ylabel="Gene pairs (symlog)")
    axes.set_title(f"{result.pairs_tested:,} tested pairs, {len(significant):,} in the network")
    axes.grid(axis="y")
    axes.legend(loc="upper left", bbox_to_anchor=(0, -0.16), ncols=2)
    return figure


@_styled
def plot_robustness(result: RobustnessResult) -> Figure:
    """Largest component and fragmentation against the fraction removed."""
    figure = Figure(figsize=(10, 4.4), layout="constrained")
    left, right = figure.subplots(1, 2)
    for name, curve in result.curves.groupby("strategy", sort=False):
        label, color, style = STRATEGY_STYLE[str(name)]
        x = 100 * curve["removed_fraction"]
        left.plot(x, curve["lcc_fraction"], color=color, linestyle=style, linewidth=2, label=label)
        right.plot(x, curve["fragmentation"], color=color, linestyle=style, linewidth=2)
        if "lcc_fraction_low" in curve and curve["lcc_fraction_low"].notna().any():
            left.fill_between(
                x, curve["lcc_fraction_low"], curve["lcc_fraction_high"], color=color, alpha=0.12,
                linewidth=0,
            )  # fmt: skip
    left.set_title("Largest component")
    left.set_ylabel("Share of all original genes")
    right.set_title("Fragmentation")
    right.set_ylabel("Unconnected share of remaining gene pairs")
    for axes in (left, right):
        axes.set_xlabel("Removed nodes or edges (%)")
        axes.set_ylim(-0.02, 1.02)
        axes.grid()
    figure.legend(loc="outside lower center", ncols=4)
    figure.suptitle(
        "Computational perturbation simulation, not a gene knockout model. Bands: 2.5-97.5 percentiles.",
        fontsize=8, color=MUTED, x=0.01, ha="left",
    )  # fmt: skip
    return figure


@_styled
def plot_comparison(results: Sequence[ComparisonResult]) -> Figure:
    """Shared and unique genes and edges for each pair of networks."""
    if not results:
        raise AnalysisError("There are no comparisons to draw.")
    figure = Figure(figsize=(10, 1.9 + 0.75 * len(results)), layout="constrained")
    panels = figure.subplots(1, 2, sharey=True)
    y = np.arange(len(results))
    for axes, what in zip(panels, ("nodes", "edges"), strict=True):
        left = np.zeros(len(results))
        parts = (
            (f"unique_{what}_first", "only in the first network", CATEGORICAL[0]),
            (f"shared_{what}", "shared", "#4a5563"),
            (f"unique_{what}_second", "only in the second network", CATEGORICAL[1]),
        )
        total = max(sum(r.summary[key] for key, _, _ in parts) for r in results) or 1
        for key, label, color in parts:
            values = np.array([r.summary[key] for r in results], dtype=float)
            axes.barh(
                y, values, left=left, height=0.38, color=color, edgecolor=SURFACE, linewidth=2,
                label=label if what == "nodes" else None,
            )  # fmt: skip
            for i, value in enumerate(values):
                if value / total > 0.06:
                    axes.text(
                        left[i] + value / 2, i, f"{int(value)}", ha="center", va="center",
                        fontsize=8, color=INK if color == CATEGORICAL[1] else "white",
                    )  # fmt: skip
            left += values
        for i, item in enumerate(results):
            score = item.summary["node_jaccard" if what == "nodes" else "edge_jaccard"]
            if score is not None:
                axes.text(left[i] + total * 0.015, i, f"J = {score:.2f}", va="center", fontsize=8)
        axes.set_xlim(0, total * 1.17)
        axes.set_title("Genes" if what == "nodes" else "Edges")
        axes.xaxis.set_major_locator(MaxNLocator(6, integer=True))
        axes.grid(axis="x")
    panels[0].set_yticks(y, [f"{r.first}\nvs {r.second}" for r in results])
    panels[0].invert_yaxis()
    figure.legend(loc="outside lower center", ncols=3)
    return figure


@_styled
def plot_evidence(network: BiologicalNetwork, positions: Positions) -> Figure:
    """Edges by evidence class, as a network and as counts."""
    graph = network.topology()
    if not graph.number_of_edges():
        raise AnalysisError("There are no edges to draw.")
    _require_drawable(graph)
    figure = Figure(figsize=(11.5, 6.5))
    left, right = figure.subplots(1, 2, width_ratios=[2.2, 1])
    figure.subplots_adjust(wspace=0.28, bottom=0.12)
    classes = [str(d.get("evidence_class", "unspecified")) for _, _, d in graph.edges(data=True)]
    sizes = {n: s * 0.55 for n, s in _node_sizes(graph).items()}
    _draw_edges(
        left, graph, positions, [EVIDENCE_STYLE[c][0] for c in classes],
        [max(w, 1.2) for w in _edge_widths(graph)], [EVIDENCE_STYLE[c][1] for c in classes], sizes,
        alpha=0.85,
    )  # fmt: skip
    left.scatter(
        [positions[n][0] for n in graph], [positions[n][1] for n in graph],
        s=[sizes[n] for n in graph], color="#4a5563", edgecolors=SURFACE, linewidths=1, zorder=3,
    )  # fmt: skip
    present = [c for c in EVIDENCE_STYLE if c in classes]
    _legend_below(
        left,
        [
            Line2D([], [], color=EVIDENCE_STYLE[c][0], linestyle=EVIDENCE_STYLE[c][1], linewidth=2.2, label=c)
            for c in present
        ],
    )  # fmt: skip
    counts = [classes.count(c) for c in present]
    y = np.arange(len(present))
    right.barh(y, counts, height=0.5, color=[EVIDENCE_STYLE[c][0] for c in present])
    for i, count in enumerate(counts):
        right.annotate(
            str(count), (count, i), xytext=(4, 0), textcoords="offset points", va="center", fontsize=8
        )
    right.set_yticks(y, present)
    right.invert_yaxis()
    right.set_xlim(0, max(counts) * 1.15)
    right.set_xlabel("Edges (primary evidence class)")
    right.xaxis.set_major_locator(MaxNLocator(5, integer=True))
    right.grid(axis="x")
    mixed = sum(";" in str(d.get("evidence_classes", "")) for _, _, d in graph.edges(data=True))
    right.set_title(f"{mixed} edges have several classes", fontsize=9, fontweight="normal")
    _finish_network(figure, left, "Interaction evidence", [])
    return figure


@_styled
def plot_enrichment(result: EnrichmentResult, limit: int = 20) -> Figure:
    """Dot plot of significant terms."""
    table = result.significant.head(limit)
    if table.empty:
        raise AnalysisError("No term is significant, so there is no enrichment dot plot.")
    table = table.sort_values(["query", "p_adjusted"], ignore_index=True)
    has_ratio = bool(table["enrichment_ratio"].notna().all())
    score = -np.log10(np.clip(table["p_adjusted"].to_numpy(dtype=float), 1e-300, 1))
    x = table["enrichment_ratio"].to_numpy(dtype=float) if has_ratio else score
    figure = Figure(figsize=(9, 2 + 0.34 * len(table)), layout="constrained")
    axes = figure.subplots()
    overlap = table["overlap"].to_numpy(dtype=float)
    sizes = _scaled(overlap, 50, 260)
    norm = Normalize(0, max(float(score.max()), 1.0))
    y = np.arange(len(table))
    dots = axes.scatter(
        x, y, s=sizes, c=score, cmap=SEQUENTIAL, norm=norm, edgecolors=INK, linewidths=0.6, zorder=3
    )
    names = [
        f"{name if len(name) <= 48 else name[:47] + '…'}  [{query}]"
        for name, query in zip(table["term_name"], table["query"], strict=True)
    ]
    axes.set_yticks(y, names)
    axes.set_ylim(len(table) - 0.4, -0.6)
    axes.set_xlim(0, float(x.max()) * 1.12)
    axes.set_xlabel("Enrichment ratio (observed / expected)" if has_ratio else "-log10 adjusted p")
    axes.set_title(f"{len(result.significant)} significant terms, {len(table)} shown")
    axes.grid()
    figure.colorbar(dots, ax=axes, label="-log10 adjusted p", shrink=0.8, pad=0.02)
    levels = sorted({int(overlap.min()), int(overlap.max())})
    marks = _scaled(levels, 50, 260) if len(levels) > 1 else sizes[:1]
    axes.legend(
        handles=[
            Line2D([], [], marker="o", linestyle="", color=NEUTRAL, markeredgecolor=INK,
                   markeredgewidth=0.6, markersize=math.sqrt(float(m)), label=f"{level} genes")
            for level, m in zip(levels, marks, strict=True)
        ],
        loc="upper left", bbox_to_anchor=(0, -0.16 - 0.5 / (2 + len(table))), ncols=2, title=None,
    )  # fmt: skip
    return figure


def write_interactive_network(
    network: BiologicalNetwork, positions: Positions, path: Path,
    communities: CommunityResult | None = None, centrality: CentralityResult | None = None,
) -> Path:  # fmt: skip
    """Write a self-contained HTML network with zoom and hover details (needs Plotly)."""
    try:
        import plotly.graph_objects as go
    except ImportError as exc:
        raise DependencyError(
            "Interactive figures need Plotly: pip install 'genenetwork[interactive]'."
        ) from exc
    graph = network.topology()
    _require_drawable(graph)
    figure = go.Figure()
    for evidence, (color, dash) in EVIDENCE_STYLE.items():
        edges = [
            (u, v) for u, v, d in graph.edges(data=True)
            if str(d.get("evidence_class", "unspecified")) == evidence
        ]  # fmt: skip
        if edges:
            figure.add_trace(
                go.Scatter(
                    x=[c for u, v in edges for c in (positions[u][0], positions[v][0], None)],
                    y=[c for u, v in edges for c in (positions[u][1], positions[v][1], None)],
                    mode="lines", hoverinfo="skip", name=f"{evidence} evidence",
                    line={"color": color, "width": 1.4,
                          "dash": {"-": "solid", "--": "dash", ":": "dot"}[dash]},
                )
            )  # fmt: skip
    member = communities.membership if communities else dict.fromkeys(graph, 1)
    values: Any = centrality.table.set_index("gene") if centrality else None
    sizes = _node_sizes(graph)
    nodes = sorted(graph)

    def describe(gene: str) -> str:
        lines = [f"<b>{gene}</b>", f"degree: {graph.degree(gene)}"]
        if communities:
            lines.append(f"module: {member[gene]}")
        if values is not None and centrality is not None:
            lines += [
                f"{METRIC_NAMES[m]}: {values.loc[gene, m]:.4g}" for m in centrality.metrics if m != "degree"
            ]
        return "<br>".join(lines)

    figure.add_trace(
        go.Scatter(
            x=[positions[n][0] for n in nodes], y=[positions[n][1] for n in nodes],
            mode="markers+text" if len(nodes) <= MAX_LABELS else "markers",
            text=nodes, textposition="top center", name="genes", customdata=[describe(n) for n in nodes],
            hovertemplate="%{customdata}<extra></extra>",
            marker={
                "size": [max(7.0, 1.3 * math.sqrt(sizes[n])) for n in nodes],
                "color": [
                    CATEGORICAL[member[n] - 1] if communities and member[n] <= 8 else "#4a5563"
                    for n in nodes
                ],
                "line": {"color": SURFACE, "width": 1.5},
            },
        )
    )  # fmt: skip
    figure.update_layout(
        title=f"{network.name}<br><sup>{LAYOUT_NOTE}</sup>", template="plotly_white",
        xaxis={"visible": False}, yaxis={"visible": False, "scaleanchor": "x"},
        legend={"orientation": "h", "y": -0.02},
    )  # fmt: skip
    figure.write_html(path, include_plotlyjs=True, full_html=True, div_id="genenetwork")
    return path
