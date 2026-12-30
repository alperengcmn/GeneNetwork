"""Statistics are compared with values derived by hand."""

import networkx as nx
import pytest
from conftest import make_network

from genenetwork.network_builder import BiologicalNetwork
from genenetwork.statistics import (
    degree_distribution,
    degree_table,
    network_statistics,
    path_statistics,
)


def test_two_triangles(two_triangles):
    stats = network_statistics(two_triangles)
    assert (stats["nodes"], stats["edges"]) == (6, 7)
    assert stats["density"] == pytest.approx(7 / 15)
    assert stats["average_degree"] == pytest.approx(14 / 6)
    # C and D have 3 neighbours with 1 of 3 possible links, the others 1 of 1.
    assert stats["average_clustering"] == pytest.approx((4 + 2 / 3) / 6)
    # 6 closed of 10 connected triples: 2 triangles x 3, and 4x1 + 2x3 triples.
    assert stats["transitivity"] == pytest.approx(6 / 10)
    assert stats["diameter"] == 3
    # Distances: 7 pairs at 1, 4 at 2, 4 at 3.
    assert stats["average_shortest_path_length"] == pytest.approx((7 + 8 + 12) / 15)
    assert stats["path_scope"] == "whole network"
    assert stats["path_note"] is None


def test_star_and_complete_graph():
    star = network_statistics(make_network(["AB", "AC", "AD", "AE"]))
    assert star["transitivity"] == 0
    assert star["degree_assortativity"] == pytest.approx(-1)
    full = network_statistics(make_network(["AB", "AC", "AD", "BC", "BD", "CD"]))
    assert full["density"] == full["average_clustering"] == full["transitivity"] == 1
    assert full["degree_assortativity"] is None


def test_disconnected_network_explains_its_paths():
    stats = network_statistics(make_network(["AB", "BC", "XY"], nodes="Z"))
    assert stats["connected_components"] == 3
    assert stats["isolated_nodes"] == 1
    assert stats["largest_component_fraction"] == pytest.approx(3 / 6)
    assert stats["diameter"] == 2
    assert stats["path_scope"] == "largest connected component"
    assert "infinite" in stats["path_note"]


def test_directed_cycle_and_chain():
    cycle = network_statistics(make_network(["AB", "BC", "CA"], directed=True))
    assert cycle["density"] == pytest.approx(3 / 6)
    assert cycle["diameter"] == 2
    assert cycle["average_shortest_path_length"] == pytest.approx(1.5)
    assert cycle["strongly_connected_components"] == 1
    assert not cycle["is_acyclic"]
    chain = network_statistics(make_network(["AB", "BC"], directed=True))
    assert chain["diameter"] is None
    assert "undefined" in chain["path_note"]
    assert chain["is_acyclic"]
    assert chain["connected_components"] == 1


def test_self_loop_does_not_change_topology():
    plain = network_statistics(make_network(["AB", "BC"]))
    loop = network_statistics(make_network(["AB", "BC", "AA"]))
    assert loop["self_loops"] == 1
    for key in ("density", "average_degree", "average_clustering", "diameter"):
        assert loop[key] == plain[key]


def test_path_limit_and_empty_network(two_triangles):
    assert "path_limit" in path_statistics(two_triangles.graph, limit=3)["path_note"]
    empty = network_statistics(BiologicalNetwork(nx.Graph(), "empty"))
    assert empty["nodes"] == 0
    assert empty["density"] is None
    assert empty["path_note"]


def test_karate_reference_values(karate):
    stats = network_statistics(karate)
    assert (stats["nodes"], stats["edges"], stats["diameter"]) == (34, 78, 5)
    graph = karate.topology()
    assert stats["average_shortest_path_length"] == pytest.approx(nx.average_shortest_path_length(graph))
    assert stats["degree_assortativity"] == pytest.approx(nx.degree_assortativity_coefficient(graph))


def test_degree_table_directed_weighted():
    network = make_network(["AB", "AC", "CB", "AA"], directed=True, weights=[1, 2, 4, 9])
    table = degree_table(network).set_index("gene")
    assert list(table.loc["A", ["degree", "in_degree", "out_degree"]]) == [2, 0, 2]
    assert table.loc["B", "weighted_in_degree"] == 5
    assert table.loc["A", "weighted_out_degree"] == 3
    assert table.loc["C", "weighted_degree"] == 6
    assert table.loc["A", "self_loop"]
    assert set(table["degree_rank"]) == {1}


def test_degree_distribution():
    table = degree_distribution(make_network(["AB", "AC", "AD"], nodes="Z"))
    assert list(table["degree"]) == [0, 1, 3]
    assert list(table["count"]) == [1, 3, 1]
    assert list(table["fraction_at_least"]) == pytest.approx([1, 0.8, 0.2])
