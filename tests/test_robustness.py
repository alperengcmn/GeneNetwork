import itertools

import networkx as nx
import pytest
from conftest import make_network

from genenetwork.network_builder import BiologicalNetwork
from genenetwork.robustness import (
    SIMULATION_LABEL,
    RobustnessConfig,
    robustness_analysis,
    simulate_removal,
)
from genenetwork.utils import AnalysisError, ConfigError


def run(network, **options):
    seed = options.pop("seed", 42)
    threads = options.pop("threads", 1)
    return robustness_analysis(network, RobustnessConfig(**options), seed, threads)


def test_complete_graph_index_is_one_half():
    network = make_network(list(itertools.combinations("ABCDEFGHIJ", 2)))
    summary = run(network, strategies=["random_nodes", "degree"], steps=10, replicates=3).summary
    # Removing any share f leaves one component with the share 1 - f.
    assert list(summary["robustness_index"]) == pytest.approx([0.5, 0.5])
    assert list(summary["fraction_removed_to_halve_lcc"]) == [0.5, 0.5]


def test_star_collapses_when_the_centre_is_removed():
    result = run(make_network(["AB", "AC", "AD", "AE"]), strategies=["degree"], steps=5)
    second = result.curves.iloc[1]
    assert second["removed"] == 1
    assert second["lcc_size"] == 1
    assert second["components"] == 4
    assert second["fragmentation"] == 1
    assert second["remaining_edges"] == 0
    last = result.curves.iloc[-1]
    assert (last["remaining_nodes"], last["lcc_fraction"]) == (0, 0)


def test_betweenness_attack_hits_the_bridge(two_triangles):
    curve = run(two_triangles, strategies=["betweenness"], steps=6).curves
    assert curve["lcc_size"][1] == 3


def test_curves_match_a_direct_recount(karate):
    curve = run(karate, strategies=["degree"], steps=34).curves
    graph = nx.Graph(karate.topology())
    for size in curve["lcc_size"][1:-1]:
        target = min(graph, key=lambda n: (-graph.degree(n), n))
        graph.remove_node(target)
        assert size == max(len(c) for c in nx.connected_components(graph))


def test_static_and_adaptive_attacks_differ(karate):
    adaptive = run(karate, strategies=["betweenness"]).summary["robustness_index"][0]
    static = run(karate, strategies=["betweenness"], recalculate=False).summary["robustness_index"][0]
    assert adaptive < static


def test_random_edges_and_reproducibility(karate):
    first = run(karate, replicates=8)
    second = run(karate, replicates=8, threads=2)
    assert first.curves.equals(second.curves)
    assert not first.curves.equals(run(karate, replicates=8, seed=1).curves)
    edges = first.curves[first.curves["strategy"] == "random_edges"]
    assert (edges["remaining_nodes"] == 34).all()
    assert edges["remaining_edges"].iloc[-1] == 0
    assert edges["lcc_size"].iloc[-1] == 1
    assert (edges["lcc_fraction_low"] <= edges["lcc_fraction"]).all()


def test_labels(karate):
    result = run(karate, strategies=["degree"])
    assert result.parameters["label"] == SIMULATION_LABEL == "computational perturbation simulation"
    assert "not predictions of gene knockout" in result.notes[0]


def test_partial_range_and_no_edges(two_triangles):
    part = run(two_triangles, strategies=["degree"], max_fraction=0.5, steps=3)
    assert part.curves["removed_fraction"].max() == pytest.approx(0.5)
    lonely = make_network([], nodes="ABC")
    assert "skipped" in run(lonely, replicates=1).notes[-1]
    with pytest.raises(AnalysisError, match="No robustness"):
        run(lonely, strategies=["random_edges"])
    with pytest.raises(AnalysisError, match="two nodes"):
        run(BiologicalNetwork(nx.Graph(), "x"))


def test_named_gene_removal(two_triangles):
    effect = simulate_removal(two_triangles, ["C"])
    assert effect["before"]["lcc_size"] == 6
    assert effect["after"]["lcc_size"] == 3
    assert effect["after"]["components"] == 2
    assert effect["lcc_change"] == -3
    with pytest.raises(AnalysisError, match="not in the network"):
        simulate_removal(two_triangles, ["Q"])
    with pytest.raises(AnalysisError, match="No genes"):
        simulate_removal(two_triangles, [])


@pytest.mark.parametrize(
    "options", [{"strategies": ["x"]}, {"strategies": []}, {"max_fraction": 0}, {"steps": 0}]
)
def test_invalid_config(options):
    with pytest.raises(ConfigError):
        RobustnessConfig(**options).validate()
