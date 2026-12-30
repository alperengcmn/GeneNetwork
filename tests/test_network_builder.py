import networkx as nx
import pytest
from conftest import make_network

from genenetwork.metadata import attach_metadata, read_metadata
from genenetwork.network_builder import (
    BuildConfig,
    aggregate,
    build_network,
    merge_tables,
    strength_to_distance,
)
from genenetwork.utils import ConfigError, IncompatibleNetworksError, InputError
from genenetwork.validation import validate_interactions

HEAD = "source\ttarget\tinteraction_type\tconfidence_score\tevidence_class\tdirection\n"


def codes(network):
    return [issue.code for issue in network.issues]


def test_every_record_is_accounted_for(table):
    parsed = table(HEAD + "A\tB\tpp\t0.9\texperimental\t\nB\tC\tpp\t0.2\texperimental\t\nA\t\tpp\t1\t\t\nX\n")
    network = build_network(parsed, BuildConfig(confidence=0.5))
    counts = network.disposition_counts()
    assert counts == {
        "used": 1, "filtered_low_confidence": 1, "missing_identifier": 1, "not usable": 1,
    }  # fmt: skip
    assert sum(counts.values()) == 4
    # C has no edge left, but it stays in the network.
    assert set(network.graph) == {"A", "B", "C"}


def test_isolated_nodes_can_be_removed_explicitly(table):
    parsed = table(HEAD + "A\tB\tpp\t0.9\t\t\nB\tC\tpp\t0.2\t\t\n")
    network = build_network(parsed, BuildConfig(confidence=0.5, isolated_nodes="remove"))
    assert set(network.graph) == {"A", "B"}
    assert "isolated_removed" in codes(network)


def test_undirected_duplicates_merge_regardless_of_order(table):
    network = build_network(table(HEAD + "A\tB\tpp\t0.5\texperimental\t\nB\tA\tpp\t0.8\texperimental\t\n"))
    data = network.graph.edges["A", "B"]
    assert network.graph.number_of_edges() == 1
    assert data["n_records"] == 2
    assert data["record_ids"] == "1;2"
    assert data["confidence_score"] == data["weight"] == 0.8
    assert data["distance"] == pytest.approx(1.25)


@pytest.mark.parametrize(
    ("method", "expected"),
    [("max", 0.8), ("min", 0.5), ("mean", 0.65), ("first", 0.5), ("noisy_or", 0.9)],
)
def test_aggregation(method, expected):
    assert aggregate([0.5, 0.8], method) == pytest.approx(expected)


def test_aggregation_errors():
    with pytest.raises(ConfigError):
        aggregate([2.0], "noisy_or")
    with pytest.raises(ConfigError):
        aggregate([2.0], "median")


MIXED = HEAD + "A\tB\tpp\t0.5\texperimental\t\nA\tB\tcoexpression\t0.9\tcorrelation\t\n"


def test_incompatible_evidence_is_not_mixed_by_default(table):
    network = build_network(table(MIXED))
    data = network.graph.edges["A", "B"]
    assert data["weight"] == 0.5
    assert data["evidence_class"] == "experimental"
    assert data["evidence_classes"] == "experimental;correlation"
    assert data["mixed_evidence"]
    assert "mixed_evidence" in codes(network)
    assert network.disposition_counts() == {"used": 1, "used_secondary": 1}


def test_evidence_policies(table):
    combined = build_network(table(MIXED), BuildConfig(evidence_policy="combine"))
    assert combined.graph.edges["A", "B"]["weight"] == 0.9
    with pytest.raises(IncompatibleNetworksError):
        build_network(table(MIXED), BuildConfig(evidence_policy="error"))


def test_type_and_class_filters(table):
    parsed = table(MIXED)
    only = build_network(parsed, BuildConfig(interaction_types=["PP"]))
    assert only.disposition_counts() == {"filtered_interaction_type": 1, "used": 1}
    only = build_network(parsed, BuildConfig(evidence_classes=["correlation"]))
    assert only.disposition_counts() == {"filtered_evidence_class": 1, "used": 1}


def test_missing_confidence_policy(table):
    parsed = table(HEAD + "A\tB\tpp\t\t\t\nA\tC\tpp\t0.9\t\t\n")
    assert build_network(parsed, BuildConfig(confidence=0.5)).graph.number_of_edges() == 1
    kept = build_network(parsed, BuildConfig(confidence=0.5, missing_confidence="keep"))
    assert kept.graph.number_of_edges() == 2
    assert not kept.weighted
    assert "unweighted_network" in codes(kept)
    with pytest.raises(ConfigError, match="needs a value"):
        build_network(parsed, BuildConfig(weight_source="confidence"))


DIRECTED = "source\ttarget\tdirection\nA\tB\tdirected\nA\tC\treverse\nB\tC\tundirected\nC\tD\t\n"


def test_directed_network(table):
    network = build_network(table(DIRECTED), BuildConfig(network_type="directed"))
    assert set(network.graph.edges) == {("A", "B"), ("C", "A"), ("B", "C"), ("C", "B"), ("C", "D")}
    assert network.graph.edges["C", "D"]["direction_assumed"]
    assert not network.graph.edges["A", "B"]["direction_assumed"]
    assert "undirected_in_directed" in codes(network)


def test_undirected_records_policy(table):
    parsed = table(DIRECTED)
    options = {"network_type": "directed", "undirected_records": "exclude"}
    assert build_network(parsed, BuildConfig(**options)).graph.number_of_edges() == 2
    options["undirected_records"] = "error"
    with pytest.raises(IncompatibleNetworksError):
        build_network(parsed, BuildConfig(**options))


def test_automatic_direction(table):
    assert build_network(table("source\ttarget\tdirection\nA\tB\t->\n")).directed
    mixed = build_network(table(DIRECTED))
    assert not mixed.directed
    assert "direction_ignored" in codes(mixed)
    assert build_network(table("source\ttarget\nA\tB\n"), BuildConfig(kind="regulatory")).directed


def test_kinds_restrict_direction(table):
    with pytest.raises(ConfigError):
        BuildConfig(kind="regulatory", network_type="undirected").validate()
    with pytest.raises(ConfigError):
        BuildConfig(kind="coexpression", network_type="directed").validate()
    parsed = table("source\ttarget\tdirection\nA\tB\t->\n")
    assert "directed_ppi" in codes(build_network(parsed, BuildConfig(kind="ppi")))


def test_self_loops_stay_in_graph_but_not_in_topology(table):
    parsed = table("source\ttarget\nA\tA\nA\tB\n")
    network = build_network(parsed)
    assert network.self_loops == 1
    assert network.topology().number_of_edges() == 1
    removed = build_network(parsed, BuildConfig(self_loops="remove"))
    assert removed.self_loops == 0
    assert removed.disposition_counts()["removed_self_loop"] == 1


def test_negative_weights_become_sign_and_strength():
    network = make_network(["AB", "BC"], weights=[-0.8, 0.4])
    assert network.graph.edges["A", "B"]["weight"] == 0.8
    assert network.graph.edges["A", "B"]["sign"] == -1


def test_zero_weights_are_reported():
    network = make_network(["AB", "BC"], weights=[0.0, 0.4])
    assert network.graph.number_of_edges() == 1
    assert network.disposition_counts() == {"used": 1, "zero_weight": 1}


def test_sign_conflict(table):
    text = "source\ttarget\tinteraction_type\nA\tB\tactivation\nA\tB\trepression\n"
    network = build_network(table(text))
    assert network.graph.edges["A", "B"]["sign_conflict"]
    assert network.graph.edges["A", "B"]["sign"] == 0


def test_extra_columns_are_preserved(table):
    network = build_network(table("source\ttarget\tpmid\tkey\nA\tB\t1\tk\nA\tB\t2\tk\n"))
    assert network.graph.edges["A", "B"]["pmid"] == "1;2"
    assert network.graph.edges["A", "B"]["input_key"] == "k"


def test_multigraph_keeps_each_evidence_line(table):
    multi = build_network(table(MIXED)).to_multigraph()
    assert multi.number_of_edges("A", "B") == 2
    directed = build_network(table(DIRECTED), BuildConfig(network_type="directed")).to_multigraph()
    assert directed.is_directed()
    assert directed.has_edge("C", "B")


def test_distance_transforms():
    assert strength_to_distance(0.5, "inverse") == 2
    assert strength_to_distance(0.75, "one_minus") == 0.25
    assert strength_to_distance(0.5, "neg_log") == pytest.approx(0.6931, abs=1e-4)
    assert strength_to_distance(1.0, "neg_log") > 0
    with pytest.raises(ConfigError):
        strength_to_distance(2, "neg_log")


def test_merge_uses_the_normal_rules(write, table):
    first = table(HEAD + "A\tB\tpp\t0.5\texperimental\t\n", name="one.tsv")
    second = table("source\ttarget\tscore\tpmid\nB\tA\t0.7\t9\nC\tD\t0.7\t8\n", name="two.tsv")
    first.nodes, second.nodes = {"Z": {"a": 1}}, {"Z": {"b": 2}}
    merged = merge_tables([first, second])
    network = build_network(merged)
    assert network.graph.edges["A", "B"]["datasets"] == "one;two"
    assert network.graph.nodes["Z"] == {"a": 1, "b": 2}
    with pytest.raises(ConfigError, match="unique"):
        merge_tables([first, first])
    with pytest.raises(ConfigError):
        merge_tables([])


def test_build_from_validated_records_and_empty_input(table):
    validated = validate_interactions(table("source\ttarget\n\tB\n"))
    network = build_network(validated)
    assert len(network.graph) == 0
    assert network.edge_table().empty
    assert network.node_table().empty


@pytest.mark.parametrize(
    "options",
    [{"network_type": "x"}, {"confidence": 2}, {"confidence_scale": 0}, {"evidence_classes": ["x"]},
     {"aggregation": "x"}],
)  # fmt: skip
def test_invalid_build_options(options):
    with pytest.raises(ConfigError):
        BuildConfig(**options).validate()


def test_undirected_projection_keeps_the_stronger_edge():
    network = make_network([("A", "B"), ("B", "A")], directed=True, weights=[0.3, 0.9])
    assert network.undirected_topology().edges["A", "B"]["weight"] == 0.9
    assert nx.number_of_edges(network.undirected_topology()) == 1


def test_metadata(write):
    network = make_network(["AB"])
    path = write("m.tsv", "Gene\tdescription\nA\tfirst\nC\tthird\n")
    attach_metadata(network, read_metadata(path))
    assert network.graph.nodes["A"]["description"] == "first"
    assert "C" not in network.graph
    assert {"metadata_only_genes", "genes_without_metadata"} <= set(codes(network))
    attach_metadata(network, read_metadata(path, "Gene"), add_missing_nodes=True)
    assert network.graph.degree("C") == 0


@pytest.mark.parametrize(
    ("name", "text", "column"),
    [
        ("m.tsv", "x\ty\nA\t1\n", None), ("m.tsv", "gene\ty\nA\t1\n", "z"),
        ("m.tsv", "gene\ty\nA\t1\nA\t2\n", None), ("m.tsv", "gene\ty\n\t1\n", None),
        ("m.tsv", "gene\ty\nA\n", None), ("m.json", "{}", None),
    ],
)  # fmt: skip
def test_metadata_errors(write, name, text, column):
    with pytest.raises(InputError):
        read_metadata(write(name, text), column)
