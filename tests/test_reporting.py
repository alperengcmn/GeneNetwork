import json

import numpy as np
import pandas as pd
import pytest
from conftest import make_network

from genenetwork import pipeline, reporting
from genenetwork.config import load_config
from genenetwork.exporters import EXPORT_FORMATS, export_network
from genenetwork.network_builder import build_network
from genenetwork.parser import read_interactions
from genenetwork.utils import ConfigError, InputError, dump_json, to_jsonable, utc_timestamp


@pytest.fixture
def document(two_triangles):
    results = pipeline.analyze_topology(two_triangles, load_config())
    return pipeline.results_document(results)


def test_json_conversion():
    value = {
        1: np.float64("nan"), "b": np.bool_(True), "c": np.arange(2), "d": pd.NA, "e": {"z", "a"},
        "f": pd.DataFrame({"x": [np.inf]}), "g": pd.Series({"k": 1}), "h": object, "i": (1, 2.5),
    }  # fmt: skip
    result = to_jsonable(value)
    assert result["1"] is None
    assert result["b"] is True
    assert result["c"] == [0, 1]
    assert result["d"] is None
    assert result["e"] == ["a", "z"]
    assert result["f"] == [{"x": None}]
    assert result["g"] == {"k": 1}
    json.dumps(result, allow_nan=False)


def test_json_report_is_strict_and_complete(tmp_path, document):
    reporting.write_reports(document, tmp_path, ["json"])

    def reject(token):
        raise AssertionError(token)

    data = json.loads((tmp_path / "results.json").read_text(encoding="utf-8"), parse_constant=reject)
    for key in ("network", "nodes", "edges", "statistics", "centrality", "communities", "robustness",
                "configuration", "software", "analysis"):  # fmt: skip
        assert data[key]
    assert data["communities"]["membership"]["A"] == 1
    assert data["hubs"]["label"] == "computational network candidate"
    assert data["software"]["version"]


def test_html_and_markdown_content(tmp_path, document):
    reporting.write_reports(document, tmp_path, ["html", "md"])
    html = (tmp_path / "report.html").read_text(encoding="utf-8")
    text = (tmp_path / "report.md").read_text(encoding="utf-8")
    for phrase in ("Limitations", "do not establish causality", "computational network candidate"):
        assert phrase in html
        assert phrase in text
    assert "Benjamini" not in text  # only methods that were used are cited
    assert "Brandes" in text
    assert "\n\n\n" not in text


def test_reports_escape_hostile_names(tmp_path):
    evil = "<script>alert(1)</script>"
    network = make_network([(evil, "B|C"), (evil, "D"), ("D", "B|C")])
    results = pipeline.analyze_topology(network, load_config(), robustness=False)
    reporting.write_reports(pipeline.results_document(results), tmp_path)
    assert evil not in (tmp_path / "report.html").read_text(encoding="utf-8")
    assert "B\\|C" in (tmp_path / "report.md").read_text(encoding="utf-8")


def test_report_can_be_rendered_again(tmp_path, document):
    reporting.write_reports(document, tmp_path / "a")
    loaded = reporting.load_document(tmp_path / "a/results.json")
    reporting.write_reports(loaded, tmp_path / "b")
    for name in ("report.html", "report.md", "results.json"):
        assert (tmp_path / "a" / name).read_bytes() == (tmp_path / "b" / name).read_bytes()


def test_bad_documents(tmp_path, write, document):
    with pytest.raises(InputError, match="Cannot read"):
        reporting.load_document(tmp_path / "none.json")
    with pytest.raises(InputError, match="not a GeneNetwork"):
        reporting.load_document(write("x.json", "{}"))
    document["figures"] = [{"id": "network", "title": "N", "files": ["figures/n.png"]}]
    with pytest.raises(InputError, match="Figure not found"):
        reporting.write_reports(document, tmp_path, ["html"])
    with pytest.raises(ConfigError):
        reporting.parse_formats(["pdf"])


@pytest.mark.parametrize(
    ("value", "text"),
    [(None, "not defined"), (float("nan"), "not defined"), (True, "yes"), (12345, "12,345"), (0.0, "0"),
     (2.0, "2"), (0.12345, "0.1235"), (1e-9, "1.00e-09"), ([], "none"), (["a", 1], "a, 1"), ("x", "x")],
)  # fmt: skip
def test_format_value(value, text):
    assert reporting.format_value(value) == text


def test_interpretation_stays_cautious():
    sparse = make_network(["AB", "CD"], nodes="E")
    results = pipeline.analyze_topology(sparse, load_config())
    text = " ".join(reporting.interpretation(to_jsonable(pipeline.results_document(results))))
    assert "It has 3 connected components" in text
    assert "not clearly more damaging" in text
    assert "hub candidates are" not in text


def test_long_gene_lists_are_shortened():
    table = reporting._table([{"genes": ";".join(f"G{i}" for i in range(20))}] * 30, ["genes"])
    assert "and 8 more" in table["rows"][0][0]
    assert (len(table["rows"]), table["total"]) == (reporting.MAX_ROWS, 30)


def test_timestamp_can_be_fixed(monkeypatch, tmp_path):
    monkeypatch.setenv("SOURCE_DATE_EPOCH", "0")
    assert utc_timestamp() == "1970-01-01T00:00:00Z"
    dump_json({"a": 1}, tmp_path / "x.json")
    assert (tmp_path / "x.json").read_text() == '{\n  "a": 1\n}\n'


@pytest.mark.parametrize("directed", [False, True])
def test_exports_can_be_read_back(tmp_path, directed):
    network = make_network(["AB", "BC", "CC"], directed=directed, nodes="Z", weights=[0.5, -0.25, 1])
    network.graph.edges["A", "B"]["odd name%"] = "x"
    network.graph.edges["A", "B"]["1st"] = [1, 2]
    network.graph.edges["A", "B"]["gone"] = None
    paths = export_network(network, tmp_path)
    assert len(paths) == len(EXPORT_FORMATS) + 1
    for kind in ("graphml", "gml", "json", "cyjs", "sif"):
        again = build_network(read_interactions(tmp_path / f"network.{kind}"), None)
        assert set(again.graph) == set(network.graph), kind
        assert again.graph.number_of_edges() == 3, kind
        if kind != "sif":
            assert again.directed == directed
            assert again.graph.edges["A", "B"]["weight"] == 0.5
    with pytest.raises(ConfigError):
        export_network(network, tmp_path, formats=["xls"])


def test_single_module_without_structure_reads_well():
    clique = make_network(["AB", "AC", "BC"])
    results = pipeline.analyze_topology(clique, load_config(), robustness=False)
    text = " ".join(reporting.interpretation(to_jsonable(pipeline.results_document(results))))
    assert "found 1 module with modularity 0.000" in text
