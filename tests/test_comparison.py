import pytest
from conftest import make_network

from genenetwork.comparison import (
    compare_networks,
    compare_pair,
    comparison_table,
    jaccard,
    map_nodes,
    overlap_coefficient,
    read_node_map,
)
from genenetwork.utils import ConfigError, IncompatibleNetworksError, InputError


def test_set_measures():
    assert jaccard({1, 2, 3}, {2, 3, 4}) == 0.5
    assert overlap_coefficient({1, 2}, {1, 2, 3, 4}) == 1
    assert jaccard(set(), set()) is None
    assert overlap_coefficient(set(), {1}) is None


def test_counts_by_hand():
    first = make_network(["AB", "BC", "CD"], name="one")
    second = make_network(["BA", "BC", "BE"], name="two")
    result = compare_pair(first, second)
    s = result.summary
    assert (s["shared_nodes"], s["unique_nodes_first"], s["unique_nodes_second"]) == (3, 1, 1)
    assert (s["shared_edges"], s["unique_edges_first"], s["unique_edges_second"]) == (2, 1, 1)
    assert s["node_jaccard"] == pytest.approx(3 / 5)
    assert s["edge_jaccard"] == pytest.approx(2 / 4)
    assert s["edge_overlap_coefficient"] == pytest.approx(2 / 3)
    # Among the shared genes A, B and C both networks have the same edges.
    assert s["edge_jaccard_shared_nodes"] == 1
    assert "Node sets differ" in result.notes[0]
    status = result.nodes.set_index("gene")["status"]
    assert (status["A"], status["D"], status["E"]) == ("shared", "only one", "only two")
    assert len(result.edges) == 4


def test_identical_networks(karate):
    result = compare_pair(karate, karate).summary
    assert result["edge_jaccard"] == result["community_ari"] == result["community_nmi"] == 1
    assert result["degree_ks_distance"] == result["degree_wasserstein"] == 0
    assert result["degree_rank_spearman"] == pytest.approx(1)


def test_rank_changes():
    first = make_network(["AB", "AC", "AD"], name="one")
    second = make_network(["BA", "BC", "BD"], name="two")
    ranks = compare_pair(first, second).rank_changes.set_index("gene")
    assert ranks.loc["B", "degree_rank_change"] == 1
    assert ranks.loc["A", "degree_rank_change"] == -1


def test_weights_and_signs():
    first = make_network(["AB", "BC", "CD"], weights=[1, 2, 3], name="one")
    second = make_network(["AB", "BC", "CD"], weights=[1, 2, -3], name="two")
    summary = compare_pair(first, second).summary
    assert summary["shared_edge_weight_spearman"] == pytest.approx(1)
    assert summary["shared_edges_with_opposite_sign"] == 0  # one side has no sign
    minus = make_network(["AB"], weights=[-1], name="m", kind="coexpression")
    text = make_network(["AB"], weights=[1], name="p", kind="coexpression")
    text.graph.edges["A", "B"]["sign"] = 1
    assert compare_pair(minus, text).summary["shared_edges_with_opposite_sign"] == 1


def test_no_shared_nodes():
    result = compare_pair(make_network(["AB"], name="one"), make_network(["XY"], name="two"))
    assert result.summary["shared_nodes"] == 0
    assert "community_ari" not in result.summary
    assert len(result.rank_changes) == 0


def test_incompatible_networks_are_refused():
    first = make_network(["AB", "BC"], name="one", kind="ppi")
    second = make_network(["AB", "CB"], directed=True, name="two", kind="regulatory")
    with pytest.raises(IncompatibleNetworksError, match="network kind"):
        compare_pair(first, second)
    result = compare_pair(first, second, allow_incompatible=True)
    assert len(result.differences) >= 2
    assert "Direction was ignored" in result.notes[0]
    assert result.summary["edge_jaccard"] == 1


def test_directed_edges_respect_orientation():
    first = make_network(["AB"], directed=True, name="one")
    second = make_network(["BA"], directed=True, name="two")
    assert compare_pair(first, second).summary["shared_edges"] == 0


def test_species_need_an_ortholog_map(write):
    human = make_network(["AB", "BC"], name="human")
    mouse = make_network(["ab", "bd"], name="mouse")
    human.organism, mouse.organism = "Homo sapiens", "Mus musculus"
    with pytest.raises(IncompatibleNetworksError, match="ortholog"):
        compare_pair(human, mouse)
    mapping = read_node_map(write("m.tsv", "human\tmouse\nA\ta\nB\tb\n"))
    mapped = map_nodes(human, mapping)
    assert "human:C" in mapped.graph
    result = compare_pair(mapped, mouse, mapped=True)
    assert result.summary["shared_edges"] == 1
    assert "organism" in result.differences[0]


@pytest.mark.parametrize("text", ["a\tb\tc\n1\t2\t3\n", "a\tb\nA\tx\nA\ty\n", "a\tb\nA\tx\nB\tx\n"])
def test_bad_ortholog_maps(write, text):
    with pytest.raises(InputError):
        read_node_map(write("m.tsv", text))


def test_several_networks():
    networks = [
        make_network(edges, name=name) for name, edges in (("a", ["AB"]), ("b", ["AB"]), ("c", ["BC"]))
    ]
    networks[0].condition = "control"
    results = compare_networks(networks)
    assert len(results) == 3
    assert "condition: control versus not given" in results[0].differences
    assert list(comparison_table(results)["first"]) == ["a", "a", "b"]
    with pytest.raises(ConfigError):
        compare_networks(networks[:1])
    with pytest.raises(ConfigError, match="unique"):
        compare_networks([networks[0], networks[0]])
