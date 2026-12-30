import pytest
from conftest import make_network

from genenetwork.centrality import centrality_analysis
from genenetwork.hubs import HUB_LABEL, identify_hubs
from genenetwork.utils import AnalysisError, ConfigError

STARS = ["AB", "AC", "AD", "AE", "AX", "XY", "XZ"]


@pytest.mark.parametrize("metric", ["degree", "betweenness", "eigenvector", "pagerank"])
def test_single_metric_finds_the_star_centre(metric):
    result = identify_hubs(centrality_analysis(make_network(STARS)), [metric], top_n=1)
    assert list(result.candidates["gene"]) == ["A"]
    assert result.candidates["label"][0] == HUB_LABEL == "computational network candidate"


def test_multi_metric_score_by_hand():
    result = identify_hubs(
        centrality_analysis(make_network(["AB", "BC"])), ["degree", "betweenness"], top_n=1
    )
    table = result.table.set_index("gene")
    assert table.loc["B", "hub_score"] == 1
    # A and C tie: each beats nobody and ties with one of two others.
    assert table.loc["A", "hub_score"] == pytest.approx(0.25)
    assert table.loc["A", "hub_rank"] == table.loc["C", "hub_rank"] == 2


def test_ties_are_included_and_reported():
    result = identify_hubs(centrality_analysis(make_network(["AB", "BC", "CA"])), ["degree"], top_n=1)
    assert len(result.candidates) == 3
    assert "ties" in result.notes[0]


def test_low_degree_genes_are_never_flagged():
    result = identify_hubs(centrality_analysis(make_network(["AB", "CD"])), ["degree"], top_n=5)
    assert result.candidates.empty
    assert "none was flagged" in result.notes[-1]


def test_fraction_and_missing_values():
    network = make_network([*STARS, "PQ", "QR", "RP"])
    result = identify_hubs(centrality_analysis(network), top_n=None, top_fraction=0.4, min_degree=1)
    assert "top 40%" in result.criterion
    assert result.table.set_index("gene").loc["P", "eigenvector_percentile"] == 0
    assert "without eigenvector" in result.notes[0]


def test_invalid_arguments(two_triangles):
    full = centrality_analysis(two_triangles)
    for options in ({"top_n": 1, "top_fraction": 0.1}, {"top_n": None}, {"top_n": 0},
                    {"top_n": None, "top_fraction": 2}):  # fmt: skip
        with pytest.raises(ConfigError):
            identify_hubs(full, **options)
    with pytest.raises(AnalysisError, match="not calculated"):
        identify_hubs(centrality_analysis(two_triangles, ["degree"]), ["pagerank"])
    with pytest.raises(AnalysisError, match="needs degree"):
        identify_hubs(centrality_analysis(two_triangles, ["pagerank"]), ["pagerank"])
