"""Database readers and mocked web services. No test opens a connection."""

import json
import urllib.error
from email.message import Message

import pytest

from genenetwork import integrations
from genenetwork.integrations import (
    dominant_string_class,
    fetch_string_network,
    gprofiler_enrichment,
    http_fetch,
)
from genenetwork.network_builder import BuildConfig, build_network
from genenetwork.parser import read_interactions
from genenetwork.utils import ExternalServiceError, InputError

API = (
    "stringId_A\tstringId_B\tpreferredName_A\tpreferredName_B\tncbiTaxonId\tscore\tnscore\tfscore\t"
    "pscore\tascore\tescore\tdscore\ttscore\n"
    "9606.P1\t9606.P2\tGA\tGB\t9606\t0.9\t0\t0\t0\t0.1\t0.8\t0.8\t0.2\n"
    "9606.P1\t9606.P3\tGA\tGC\t9606\t0.5\t0\t0\t0\t0.4\t0\t0\t0.1\n"
)


def test_string_api_table(write):
    table = read_interactions(write("s.tsv", API), "string")
    network = build_network(table)
    assert network.graph.edges["GA", "GB"]["evidence_class"] == "experimental"
    assert network.graph.edges["GA", "GC"]["evidence_class"] == "correlation"
    assert network.graph.edges["GA", "GB"]["escore"] == "0.8"
    assert "not proof" in table.notes[0].message


def test_string_links_file_counts_mirrored_pairs_once(write):
    text = "protein1 protein2 combined_score\nA B 900\nB A 900\nA C 300\nC A 300\n"
    table = read_interactions(write("l.txt", text), "string")
    network = build_network(table, BuildConfig(confidence=0.7, confidence_scale=1000))
    assert network.graph.number_of_edges() == 1
    assert "2 lines repeat" in table.notes[1].message
    assert network.graph.edges["A", "B"]["evidence_class"] == "database"


def test_dominant_channel():
    assert dominant_string_class({"textmining": "500", "database": "400"}) == "predicted"
    assert dominant_string_class({}) == "database"


BIOGRID = [
    "#BioGRID Interaction ID", "Official Symbol Interactor A", "Official Symbol Interactor B",
    "Experimental System", "Experimental System Type", "Publication Source", "Score",
]  # fmt: skip


def test_biogrid(write):
    text = "\t".join(BIOGRID) + "\n1\tGA\tGB\tTwo-hybrid\tphysical\tPUBMED:1\t-\n"
    text += "2\tGA\tGC\tSynthetic Lethality\tgenetic\tPUBMED:2\t-7.5\n"
    network = build_network(read_interactions(write("b.txt", text), "biogrid"))
    data = network.graph.edges["GA", "GB"]
    assert data["evidence_class"] == "experimental"
    assert data["interaction_type"] == "physical interaction"
    assert data["publication"] == "PUBMED:1"
    assert not network.weighted
    assert network.graph.edges["GA", "GC"]["biogrid_score"] == "-7.5"


def test_mitab(write):
    cells = [
        "uniprotkb:P1", "uniprotkb:P2", "-", "-",
        "psi-mi:ga_human(display_long)|uniprotkb:GA(gene name)", "uniprotkb:unnamed",
        'psi-mi:"MI:0018"(two hybrid)', "-", "pubmed:1", "-", "-",
        'psi-mi:"MI:0915"(physical association)', 'psi-mi:"MI:0469"(IntAct)', "-", "intact-miscore:0.56",
    ]  # fmt: skip
    text = "#header\n" + "\t".join(cells) + "\nshort\n"
    text += "\t".join([*cells, *["-"] * 20, "true"]) + "\n"
    table = read_interactions(write("i.mitab", text))
    row = table.records.iloc[0]
    assert (row["source_gene"], row["target_gene"]) == ("GA", "P2")
    assert row["interaction_type"] == "physical association"
    assert row["evidence_source"] == "IntAct: two hybrid"
    assert row["confidence_score"] == "0.56"
    assert [issue.code for issue in table.malformed] == ["field_count", "negative_interaction"]


@pytest.mark.parametrize("kind", ["string", "biogrid"])
def test_wrong_file_for_format(write, kind):
    with pytest.raises(InputError, match="is not a"):
        read_interactions(write("x.tsv", "a\tb\n1\t2\n"), kind)


def test_fetch_string(tmp_path):
    calls = []

    def fake(url, data, headers):
        calls.append((url, data))
        return b"string_version\tstable_address\n12.5\thttps://x\n" if "version" in url else API.encode()

    output = tmp_path / "s.tsv"
    info = fetch_string_network(["GA", "GB", "GA"], 9606, output, fetch=fake)
    assert info["version"] == "12.5"
    assert info["genes"] == ["GA", "GB"]
    assert b"species=9606" in calls[1][1]
    assert output.read_text() == API


def test_fetch_string_errors(tmp_path):
    path = tmp_path / "s.tsv"
    for options in ({"genes": []}, {"required_score": 2000}, {"network_type": "x"}):
        with pytest.raises(InputError):
            fetch_string_network(**{"genes": ["A"], "species": 1, "output": path, **options})
    with pytest.raises(ExternalServiceError, match="version"):
        fetch_string_network(["A"], 1, path, fetch=lambda *a: b"")
    with pytest.raises(ExternalServiceError, match="unexpected answer"):
        fetch_string_network(["A"], 1, path, fetch=lambda *a: b"v\ta\n1\t2\n")
    assert not path.exists()


def answer():
    item = {
        "query": "M1", "source": "GO:BP", "native": "GO:X", "name": "demo", "p_value": 0.01,
        "significant": True, "intersection_size": 2, "query_size": 3, "term_size": 10,
        "effective_domain_size": 100, "intersections": [["IDA"], [], ["IEA"]],
    }  # fmt: skip
    mapping = {"A": ["E1"], "B": ["E2"], "C": ["E3"]}
    genes = {"failed": ["ZZ"], "query": {"M1": {"mapping": mapping, "ensgs": ["E1", "E2", "E3"]}}}
    return {"result": [item], "meta": {"genes_metadata": genes, "version": "v1", "timestamp": "now"}}


def test_gprofiler():
    sent = []

    def fake(url, data, headers):
        sent.append(json.loads(data))
        return json.dumps(answer()).encode()

    result = gprofiler_enrichment({"M1": ["B", "A", "C"]}, "hsapiens", ["A", "B", "C", "D"], fetch=fake)
    row = result.table.iloc[0]
    assert row["overlap_genes"] == "A;C"
    assert row["p_adjusted"] == 0.01
    assert row["enrichment_ratio"] == pytest.approx((2 / 3) / 0.1)
    assert 0 < row["p_value"] < 0.05
    assert sent[0]["domain_scope"] == "custom"
    assert result.annotation["version"] == "v1"
    assert "ZZ" in result.notes[1]
    empty = {**answer(), "result": []}
    nothing = gprofiler_enrichment({"M1": ["A"]}, "x", fetch=lambda *a: json.dumps(empty).encode())
    assert nothing.table.empty
    assert nothing.significant.empty


def test_gprofiler_errors():
    with pytest.raises(InputError):
        gprofiler_enrichment({"M1": []}, "hsapiens")
    for body in (b"<html>", b"{}"):
        with pytest.raises(ExternalServiceError, match="unexpected"):
            gprofiler_enrichment({"M1": ["A"]}, "hsapiens", fetch=lambda *a, body=body: body)


def test_http_errors(monkeypatch):
    class Answer:
        def __enter__(self):
            return self

        def __exit__(self, *args):
            return False

        def read(self):
            return b"ok"

    monkeypatch.setattr(integrations.urllib.request, "urlopen", lambda *a, **k: Answer())
    assert http_fetch("https://example.org", None, {}) == b"ok"
    for error, text in (
        (urllib.error.HTTPError("u", 503, "x", Message(), None), "503"),
        (urllib.error.URLError("offline"), "could not be reached"),
    ):

        def fail(*args, error=error, **kwargs):
            raise error

        monkeypatch.setattr(integrations.urllib.request, "urlopen", fail)
        with pytest.raises(ExternalServiceError, match=text):
            http_fetch("https://example.org", None, {})
