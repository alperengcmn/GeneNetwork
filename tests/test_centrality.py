"""Centralities are checked by hand, by brute force and against python-igraph."""

import itertools

import networkx as nx
import numpy as np
import pytest
from conftest import make_network

from genenetwork import centrality
from genenetwork.centrality import betweenness, centrality_analysis, eigenvector, parse_metrics
from genenetwork.network_builder import BiologicalNetwork
from genenetwork.utils import AnalysisError, ConfigError


def values(network, **options):
    return centrality_analysis(network, **options).table.set_index("gene")


def brute_force_betweenness(graph, weight=None):
    """Definition of betweenness by listing every shortest path."""
    n = len(graph)
    score = dict.fromkeys(graph, 0.0)
    for s, t in itertools.permutations(graph, 2):
        if nx.has_path(graph, s, t):
            paths = list(nx.all_shortest_paths(graph, s, t, weight=weight))
            for node in graph:
                if node not in (s, t):
                    score[node] += sum(node in path for path in paths) / len(paths)
    return {node: value / ((n - 1) * (n - 2)) for node, value in score.items()}


def test_star_by_hand():
    table = values(make_network(["AB", "AC", "AD", "AE"]))
    assert table.loc["A", "degree"] == 1
    assert table.loc["A", "betweenness"] == 1
    assert table.loc["B", "betweenness"] == 0
    assert table.loc["A", "closeness"] == 1
    assert table.loc["B", "closeness"] == pytest.approx(4 / 7)
    assert table.loc["B", "harmonic"] == pytest.approx((1 + 3 / 2) / 4)
    assert table.loc["A", "eigenvector"] == pytest.approx(1 / np.sqrt(2))
    assert table.loc["B", "eigenvector"] == pytest.approx(1 / np.sqrt(8))
    assert set(table["k_core"]) == {1}
    assert table.loc["A", "degree_rank"] == 1
    assert set(table["degree_rank"][1:]) == {2}


def test_path_betweenness_by_hand():
    table = values(make_network(["AB", "BC", "CD"]))
    # B lies on A-C and A-D: 2 of 3 pairs.
    assert table.loc["B", "betweenness"] == pytest.approx(2 / 3)


@pytest.mark.parametrize("directed", [False, True])
@pytest.mark.parametrize("weighted", [False, True])
def test_betweenness_matches_brute_force(directed, weighted):
    graph = nx.gnp_random_graph(9, 0.3, seed=5, directed=directed)
    names = "ABCDEFGHI"
    edges = [(names[u], names[v]) for u, v in graph.edges()]
    weights = [1 + (i * 7) % 5 for i in range(len(edges))] if weighted else None
    network = make_network(edges, directed, names, weights)
    expected = brute_force_betweenness(network.topology(), network.distance_key)
    result = values(network, metrics=["betweenness"])["betweenness"]
    for node, value in expected.items():
        assert result[node] == pytest.approx(value, abs=1e-12)


def test_agreement_with_igraph(karate):
    igraph = pytest.importorskip("igraph")
    graph = karate.topology()
    names = sorted(graph)
    other = igraph.Graph.TupleList(graph.edges())
    order = [other.vs.find(name=name).index for name in names]
    table = values(karate)
    n = len(names)
    reference = {
        "betweenness": np.array(other.betweenness()) / ((n - 1) * (n - 2) / 2),
        "closeness": np.array(other.closeness()),
        "harmonic": np.array(other.harmonic_centrality()),
        "pagerank": np.array(other.pagerank(damping=0.85)),
        "k_core": np.array(other.coreness()),
    }
    for metric, expected in reference.items():
        np.testing.assert_allclose(table.loc[names, metric], expected[order], atol=1e-8, err_msg=metric)
    vector = np.array(other.eigenvector_centrality())
    np.testing.assert_allclose(
        table.loc[names, "eigenvector"], (vector / np.linalg.norm(vector))[order], atol=1e-6
    )


def test_pagerank_solves_its_equation():
    network = make_network(["AB", "BC", "CA", "CD"], directed=True)
    pr = values(network)["pagerank"]
    assert pr.sum() == pytest.approx(1)
    # D has no outgoing edge, so its rank is spread over all nodes.
    base = 0.15 / 4 + 0.85 * pr["D"] / 4
    assert pr["B"] == pytest.approx(base + 0.85 * pr["A"], abs=1e-9)
    assert pr["D"] == pytest.approx(base + 0.85 * pr["C"] / 2, abs=1e-9)


def test_weights_mean_strength():
    # The strong route A-C-B is shorter than the weak direct edge.
    network = make_network(["AB", "AC", "CB"], weights=[0.1, 1.0, 1.0])
    table = values(network)
    assert table.loc["C", "betweenness"] == 1
    assert table.loc["C", "eigenvector"] == table["eigenvector"].max()


def test_disconnected_network():
    result = centrality_analysis(make_network(["AB", "BC", "XY"], nodes="Z"))
    table = result.table.set_index("gene")
    assert np.isnan(table.loc["X", "eigenvector"])
    assert np.isnan(table.loc["Z", "eigenvector"])
    assert table.loc["Z", "closeness"] == table.loc["Z", "harmonic"] == 0
    # Wasserman-Faust: (reachable / (n - 1)) * (reachable / total distance).
    assert table.loc["X", "closeness"] == pytest.approx(1 / 5)
    assert any("largest" in note for note in result.notes)
    assert any("Wasserman" in note for note in result.notes)


def test_eigenvector_is_undefined_for_acyclic_and_tied_components():
    scores, notes = eigenvector(make_network(["AB", "BC"], directed=True).graph)
    assert all(np.isnan(v) for v in scores.values())
    assert "undefined" in notes[0]
    scores, notes = eigenvector(make_network(["XY", "AB"]).graph)
    assert scores["A"] == pytest.approx(1 / np.sqrt(2))
    assert np.isnan(scores["X"])
    assert "share this size" in notes[0]
    assert eigenvector(nx.Graph()) == ({}, [])


def test_eigenvector_fallback_when_power_iteration_fails(karate):
    exact, _ = eigenvector(karate.topology())
    fallback, notes = eigenvector(karate.topology(), max_iter=1)
    assert "did not converge" in notes[0]
    for node, value in exact.items():
        assert fallback[node] == pytest.approx(value, abs=1e-6)


def test_eigenvector_fallback_weighted_directed():
    network = make_network(["AB", "BC", "CA", "AC"], directed=True, weights=[1, 2, 3, 1])
    exact, _ = eigenvector(network.topology(), "weight")
    fallback, _ = eigenvector(network.topology(), "weight", max_iter=1)
    assert fallback == pytest.approx(exact, abs=1e-6)


def test_pagerank_failure_is_reported(monkeypatch, two_triangles):
    def fail(*args, **kwargs):
        raise nx.PowerIterationFailedConvergence(1)

    monkeypatch.setattr(centrality.nx, "pagerank", fail)
    result = centrality_analysis(two_triangles, ["pagerank"])
    assert result.table["pagerank"].isna().all()
    assert "did not converge" in result.notes[0]


def test_threads_and_samples_give_reproducible_results():
    graph = nx.gnp_random_graph(150, 0.04, seed=2)
    network = make_network([(f"G{u:03d}", f"G{v:03d}") for u, v in graph.edges()])
    one = values(network, metrics=["betweenness"])["betweenness"]
    two = values(network, metrics=["betweenness"], threads=2)["betweenness"]
    assert (one == two).all()
    reference = nx.betweenness_centrality(network.topology())
    np.testing.assert_allclose(one, [reference[g] for g in one.index], atol=1e-12)
    sampled = centrality_analysis(network, ["betweenness"], betweenness_samples=30)
    again = centrality_analysis(network, ["betweenness"], betweenness_samples=30)
    assert sampled.table.equals(again.table)
    assert "estimated" in sampled.notes[0]


def test_tiny_networks():
    assert betweenness(make_network(["AB"]).graph) == {"A": 0, "B": 0}
    single = values(make_network([], nodes="A"))
    assert single.loc["A", "degree"] == 0


def test_arguments(two_triangles):
    assert parse_metrics(["k-core", "Degree"]) == ["degree", "k_core"]
    with pytest.raises(ConfigError):
        parse_metrics(["fame"])
    for options in ({"damping": 1}, {"betweenness_samples": 0}, {"threads": 0}):
        with pytest.raises(ConfigError):
            centrality_analysis(two_triangles, **options)
    with pytest.raises(AnalysisError):
        centrality_analysis(BiologicalNetwork(nx.Graph(), "x"))
