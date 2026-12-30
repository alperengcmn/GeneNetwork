import subprocess
import sys

import networkx as nx
import numpy as np
import pytest
from conftest import make_network

from genenetwork import communities
from genenetwork.communities import (
    adjusted_rand_index,
    detect_communities,
    leiden_available,
    modularity,
    normalized_mutual_information,
)
from genenetwork.network_builder import BiologicalNetwork
from genenetwork.utils import AnalysisError, ConfigError, DependencyError

ALGORITHMS = [
    "louvain",
    "greedy",
    pytest.param("leiden", marks=pytest.mark.skipif(not leiden_available(), reason="igraph missing")),
]


@pytest.mark.parametrize("algorithm", ALGORITHMS)
def test_two_triangles(two_triangles, algorithm):
    result = detect_communities(two_triangles, algorithm)
    assert result.communities == [["A", "B", "C"], ["D", "E", "F"]]
    # Q = 2 x (3/7 - (7/14)^2) = 5/14.
    assert result.modularity == pytest.approx(5 / 14)
    row = result.modules.iloc[0]
    assert (row["internal_edges"], row["external_edges"]) == (3, 1)
    assert row["internal_density"] == 1
    assert row["external_density"] == pytest.approx(1 / 9)
    assert row["conductance"] == pytest.approx(1 / 7)


@pytest.mark.parametrize("algorithm", ALGORITHMS)
def test_planted_partition_is_recovered(algorithm):
    graph = nx.planted_partition_graph(4, 20, 0.6, 0.02, seed=1)
    network = make_network([(f"G{u:02d}", f"G{v:02d}") for u, v in graph.edges()])
    result = detect_communities(network, algorithm, runs=3)
    truth = {f"G{node:02d}": node // 20 for node in graph}
    assert adjusted_rand_index(result.membership, truth) == pytest.approx(1)


def test_karate_modularity_is_near_the_published_optimum(karate):
    # The maximum for this network is Q = 0.4198 (Brandes et al. 2008).
    result = detect_communities(karate, "louvain")
    assert 0.41 < result.modularity <= 0.4198 + 1e-4
    assert result.stability["runs"] == 10
    assert 0 < result.stability["mean_pairwise_ari"] <= 1


def test_weighted_modularity_by_hand():
    network = make_network(["AB", "BC", "CD"], weights=[4, 1, 4])
    result = detect_communities(network)
    assert result.communities == [["A", "B"], ["C", "D"]]
    assert result.modularity == pytest.approx(8 / 9 - 2 * (9 / 18) ** 2)
    assert result.modules["internal_weight"][0] == 4


def test_components_isolates_and_no_edges():
    result = detect_communities(make_network(["AB", "CD", "DE"], nodes="Z"), "components")
    assert result.communities == [["C", "D", "E"], ["A", "B"], ["Z"]]
    assert result.stability == {}
    empty = detect_communities(make_network([], nodes="AB"))
    assert empty.modularity is None
    assert len(empty.communities) == 2


def test_direction_and_sign_notes():
    network = make_network(["AB", "BA", "BC"], directed=True, weights=[1, 1, -1])
    notes = " ".join(detect_communities(network).notes)
    assert "direction was ignored" in notes
    assert "Negative edges" in notes


def test_result_does_not_depend_on_hash_seed():
    code = (
        "import networkx as nx, sys; sys.path.insert(0, 'tests')\n"
        "from conftest import make_network\n"
        "from genenetwork.communities import detect_communities\n"
        "g = nx.gnp_random_graph(60, 0.08, seed=3)\n"
        "n = make_network([(f'G{u}', f'G{v}') for u, v in g.edges()])\n"
        "print([detect_communities(n, a, runs=2).membership for a in ('louvain', 'greedy')])"
    )
    outputs = {
        subprocess.run(
            [sys.executable, "-c", code],
            env={"PYTHONHASHSEED": seed},
            capture_output=True,
            text=True,
            check=True,
        ).stdout
        for seed in ("1", "2", "3")
    }
    assert len(outputs) == 1


def test_agreement_measures():
    first = {"a": 1, "b": 1, "c": 2, "d": 2}
    assert adjusted_rand_index(first, {"a": 9, "b": 9, "c": 7, "d": 7}) == 1
    assert normalized_mutual_information(first, {"a": 9, "b": 9, "c": 7, "d": 7}) == pytest.approx(1)
    crossed = {"a": 1, "b": 2, "c": 1, "d": 2}
    assert adjusted_rand_index(first, crossed) == pytest.approx(-0.5)
    assert normalized_mutual_information(first, crossed) == pytest.approx(0, abs=1e-12)
    assert adjusted_rand_index({"a": 1}, {"a": 1}) == 1
    assert normalized_mutual_information({}, {}) == 1
    assert normalized_mutual_information({"a": 1, "b": 1}, {"a": 1, "b": 1}) == 1
    with pytest.raises(AnalysisError):
        adjusted_rand_index({"a": 1}, {"b": 1})


def test_modularity_agrees_with_definition(karate):
    graph = karate.topology()
    groups = detect_communities(karate, "greedy").communities
    matrix = nx.to_numpy_array(graph, nodelist=sorted(graph))
    index = {node: i for i, node in enumerate(sorted(graph))}
    k, two_m = matrix.sum(axis=0), matrix.sum()
    expected = 0.0
    for group in groups:
        rows = [index[node] for node in group]
        expected += (matrix - np.outer(k, k) / two_m)[np.ix_(rows, rows)].sum() / two_m
    assert modularity(graph, [set(g) for g in groups]) == pytest.approx(expected)


def test_missing_igraph(monkeypatch, two_triangles):
    monkeypatch.setitem(sys.modules, "igraph", None)
    assert not communities.leiden_available()
    with pytest.raises(DependencyError, match="pip install"):
        detect_communities(two_triangles, "leiden")


def test_arguments(two_triangles):
    for options in ({"algorithm": "x"}, {"resolution": 0}, {"runs": 0}):
        with pytest.raises(ConfigError):
            detect_communities(two_triangles, **options)
    with pytest.raises(AnalysisError):
        detect_communities(BiologicalNetwork(nx.Graph(), "x"))
