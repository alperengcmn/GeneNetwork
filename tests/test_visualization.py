import sys

import networkx as nx
import numpy as np
import pytest
from conftest import make_network

from genenetwork import visualization as viz
from genenetwork.centrality import centrality_analysis
from genenetwork.communities import detect_communities
from genenetwork.comparison import compare_pair
from genenetwork.enrichment import read_enrichment_results
from genenetwork.hubs import identify_hubs
from genenetwork.network_builder import BiologicalNetwork
from genenetwork.utils import AnalysisError, DependencyError


def test_layout_is_deterministic_and_separates_components():
    network = make_network(["AB", "BC", "CA", "XY"], nodes="Z")
    first, second = viz.network_layout(network.graph), viz.network_layout(network.graph)
    assert first == second
    assert set(first) == set(network.graph)
    assert max(first[g][0] for g in "ABC") < min(first[g][0] for g in "XY") or (
        min(first[g][1] for g in "ABC") > max(first[g][1] for g in "XY")
    )
    assert viz.network_layout(nx.Graph()) == {}


def test_large_component_uses_seeded_layout():
    graph = nx.relabel_nodes(nx.barabasi_albert_graph(120, 2, seed=1), str)
    assert viz.network_layout(graph, 7) == viz.network_layout(graph, 7)
    assert viz.network_layout(graph, 7) != viz.network_layout(graph, 8)


def test_saved_files_are_identical_between_runs(tmp_path, example):
    positions = viz.network_layout(example.topology())
    contents = []
    for run in ("a", "b"):
        figure = viz.plot_network(example, positions)
        paths = viz.save_figure(figure, tmp_path / run, "network", dpi=80)
        contents.append([path.read_bytes() for path in paths])
    assert contents[0] == contents[1]
    assert contents[0][0].startswith(b"\x89PNG")
    assert b"<svg" in contents[0][1]


def test_labels_do_not_overlap(two_triangles):
    from matplotlib.backends.backend_agg import FigureCanvasAgg

    figure = viz.plot_network(two_triangles, viz.network_layout(two_triangles.graph))
    canvas = FigureCanvasAgg(figure)
    canvas.draw()
    texts = [t for t in figure.axes[0].texts if len(t.get_text()) == 1]
    boxes = [t.get_window_extent(canvas.get_renderer()) for t in texts]
    assert len(boxes) == 6
    assert not any(a.overlaps(b) for i, a in enumerate(boxes) for b in boxes[i + 1 :])


def test_modularity_contributions_add_up(karate):
    result = detect_communities(karate)
    parts = viz.modularity_contributions(karate, result)
    assert parts["contribution"].sum() == pytest.approx(result.modularity)


def test_directed_and_many_modules():
    edges = [(f"{c}{i}", f"{c}{j}") for c in "ABCDEFGHIJ" for i, j in ((0, 1), (1, 2), (2, 0), (0, 2))]
    network = make_network(edges, directed=True)
    positions = viz.network_layout(network.graph)
    assert viz.plot_network(network, positions).axes
    result = detect_communities(network, "components")
    labels = [
        t.get_text()
        for t in viz.plot_communities(network, result, positions).axes[0].get_legend().get_texts()
    ]
    assert len(labels) == 9
    assert "other" in labels[-1]


def test_dense_directed_network_omits_arrowheads():
    names = [f"G{i}" for i in range(45)]
    network = make_network([(a, b) for a in names for b in names if a != b], directed=True)
    figure = viz.plot_network(network, viz.network_layout(network.graph))
    assert "Arrowheads are omitted" in figure.texts[0].get_text()


def test_many_nodes_limit_labels_and_drawing():
    graph = nx.barabasi_albert_graph(100, 1, seed=1)
    network = make_network([(f"G{u}", f"G{v}") for u, v in graph.edges()])
    figure = viz.plot_network(network, viz.network_layout(network.graph))
    assert "60 genes with the highest degree of 100" in figure.texts[0].get_text()
    huge = BiologicalNetwork(nx.empty_graph(viz.MAX_DRAWN_NODES + 1), "huge")
    assert viz.network_layout(huge.graph) == {}
    with pytest.raises(AnalysisError, match="too many"):
        viz.plot_network(huge, {})


def test_networks_without_content(write):
    empty = BiologicalNetwork(nx.Graph(), "empty")
    with pytest.raises(AnalysisError):
        viz.plot_network(empty, {})
    lonely = make_network([], nodes="AB")
    positions = viz.network_layout(lonely.graph)
    with pytest.raises(AnalysisError, match="no edges"):
        viz.plot_evidence(lonely, positions)
    with pytest.raises(AnalysisError, match="undefined"):
        viz.plot_modularity(lonely, detect_communities(lonely))
    centrality = centrality_analysis(lonely, ["eigenvector", "degree"])
    with pytest.raises(AnalysisError, match="no hub"):
        viz.plot_hub_network(lonely, identify_hubs(centrality, ["degree"]), positions)
    with pytest.raises(AnalysisError):
        viz.plot_comparison([])
    nothing = write("e.txt", "Term\tOverlap\tP-value\tAdjusted P-value\tGenes\nd\t3/40\t0.5\t0.9\tA\n")
    with pytest.raises(AnalysisError, match="No term"):
        viz.plot_enrichment(read_enrichment_results(nothing))
    acyclic = make_network(["AB", "BC"], directed=True)
    with pytest.raises(AnalysisError):
        viz.plot_centrality(centrality_analysis(acyclic, ["eigenvector"]))
    assert viz.plot_centrality(centrality_analysis(acyclic)).axes


def test_enrichment_without_ratio(write):
    text = "Term\tOverlap\tP-value\tAdjusted P-value\tGenes\nd\t3/40\t0.001\t0.01\tA\n"
    figure = viz.plot_enrichment(read_enrichment_results(write("e.txt", text)))
    assert "adjusted p" in figure.axes[0].get_xlabel()


def test_comparison_without_edges():
    first, second = make_network([], nodes="AB", name="a"), make_network([], nodes="AB", name="b")
    assert viz.plot_comparison([compare_pair(first, second)]).axes


def test_interactive_network(tmp_path, monkeypatch, example):
    positions = viz.network_layout(example.topology())
    pytest.importorskip("plotly")
    path = viz.write_interactive_network(
        example, positions, tmp_path / "n.html", detect_communities(example), centrality_analysis(example)
    )
    text = path.read_text(encoding="utf-8")
    assert "module: 1" in text
    assert "<script src=" not in text  # works offline
    viz.write_interactive_network(example, positions, tmp_path / "plain.html")
    monkeypatch.setitem(sys.modules, "plotly.graph_objects", None)
    with pytest.raises(DependencyError, match="Plotly"):
        viz.write_interactive_network(example, positions, tmp_path / "x.html")


def test_scaling_of_equal_values():
    assert np.allclose(viz._scaled([2, 2], 1, 3), 2)
