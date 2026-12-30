import gzip
import json

import networkx as nx
import pytest

from genenetwork.parser import (
    detect_format,
    is_missing_identifier,
    read_expression,
    read_gene_list,
    read_interactions,
    table_from_graph,
)
from genenetwork.utils import InputError


def pairs(table):
    return list(zip(table.records["source_gene"], table.records["target_gene"], strict=True))


def test_tsv_and_csv_give_the_same_records(write):
    tsv = read_interactions(write("a.tsv", "source_gene\ttarget_gene\tconfidence_score\nA\tB\t0.5\n"))
    csv = read_interactions(write("a.csv", "source_gene,target_gene,confidence_score\nA,B,0.5\n"))
    assert pairs(tsv) == pairs(csv) == [("A", "B")]
    assert tsv.records["confidence_score"][0] == "0.5"
    assert len(tsv.sha256) == 64


def test_csv_quotes_blank_lines_bom_and_comments(write):
    path = write("a.csv", '\ufeff# made by hand\nsource,target,note\n"A","B","x, y"\n\nC,D,z\n')
    table = read_interactions(path)
    assert pairs(table) == [("A", "B"), ("C", "D")]
    assert table.records["note"][0] == "x, y"
    assert table.extra_columns == ["note"]
    assert list(table.records["line"]) == [3, 5]


def test_malformed_lines_are_kept_with_line_and_text(table):
    parsed = table("source\ttarget\nA\tB\nC\nD\tE\tF\n")
    assert pairs(parsed) == [("A", "B")]
    assert [(i.line, i.raw) for i in parsed.malformed] == [(3, "C"), (4, "D\tE\tF")]


def test_gene_symbols_that_look_like_missing_values(table):
    parsed = table("source\ttarget\nna\tnan\nNA\tB\n")
    assert pairs(parsed) == [("na", "nan"), (None, "B")]
    assert is_missing_identifier(float("nan"))
    assert is_missing_identifier(None)


def test_column_map_and_ambiguous_columns(table):
    parsed = table(
        "x\ty\tscore\tcombined_score\nA\tB\t1\t0.4\n",
        column_map={"source_gene": "x", "target_gene": "y"},
    )
    assert parsed.records["confidence_score"][0] == "0.4"
    assert parsed.records["score"][0] == "1"
    assert parsed.notes[0].code == "ambiguous_column"


@pytest.mark.parametrize(
    ("mapping", "message"),
    [({"gene": "x"}, "Unknown canonical"), ({"source_gene": "z"}, "not in the file")],
)
def test_invalid_column_map(table, mapping, message):
    with pytest.raises(InputError, match=message):
        table("x\ty\nA\tB\n", column_map=mapping)


def test_reserved_input_columns_are_renamed(table):
    parsed = table("source\ttarget\tline\tdataset\nA\tB\t77\tmine\n")
    assert parsed.records["input_line"][0] == "77"
    assert parsed.records["line"][0] == 2


def test_cytoscape_edge_table(table):
    parsed = table("shared name\tinteraction\nTP (x) (pp) B\tpp\nA (pd) B\tpd\nbroken\tpp\n")
    assert pairs(parsed) == [("TP (x)", "B"), ("A", "B")]
    assert parsed.records["interaction_type"][1] == "pd"
    assert parsed.malformed[0].code == "cytoscape_name"


def test_unknown_header_is_explained(table):
    with pytest.raises(InputError, match="no source and target"):
        table("a\tb\n1\t2\n")


def test_duplicate_header_and_empty_files(table):
    with pytest.raises(InputError, match="duplicated column"):
        table("source\tsource\nA\tB\n")
    with pytest.raises(InputError, match="is empty"):
        table("\n")
    with pytest.raises(InputError, match="no usable"):
        table("source\ttarget\n")


def test_edgelist(write):
    table = read_interactions(write("n.edgelist", "# c\nA B\nB C 0.5\nC,D\nbad\n"))
    assert pairs(table) == [("A", "B"), ("B", "C"), ("C", "D")]
    assert table.records["weight"][1] == "0.5"
    assert table.malformed[0].line == 5


def test_txt_is_classified_by_content(write):
    assert read_interactions(write("a.txt", "A B\n")).input_format == "edgelist"
    assert read_interactions(write("b.txt", "source\ttarget\nA\tB\n")).input_format == "tsv"
    with pytest.raises(InputError, match="empty"):
        read_interactions(write("c.txt", ""))


def test_sif_multiple_targets_and_isolated_node(write):
    table = read_interactions(write("n.sif", "A pp B C\nD\n\nE pp\n"))
    assert pairs(table) == [("A", "B"), ("A", "C")]
    assert list(table.nodes) == ["D"]
    assert len(table.malformed) == 1


@pytest.mark.parametrize("directed", [False, True])
@pytest.mark.parametrize("kind", ["graphml", "gml", "json"])
def test_graph_files_keep_attributes(tmp_path, kind, directed):
    graph = nx.DiGraph() if directed else nx.Graph()
    graph.add_node("X", role="lonely")
    graph.add_edge("A", "B", weight=0.25, interaction_type="activation", note="n1")
    path = tmp_path / f"g.{kind}"
    if kind == "graphml":
        nx.write_graphml_xml(graph, path)
    elif kind == "gml":
        nx.write_gml(graph, path, stringizer=str)
    else:
        path.write_text(json.dumps(nx.node_link_data(graph, edges="links")))
    table = read_interactions(path)
    row = table.records.iloc[0]
    assert float(row["weight"]) == 0.25
    assert row["note"] == "n1"
    assert row["direction"] == ("directed" if directed else "undirected")
    assert table.nodes["X"] == {"role": "lonely"}


def test_cytoscape_json_both_layouts(write):
    nodes = [{"data": {"id": "A"}}, {"data": {"id": "B"}}]
    edges = [{"data": {"source": "A", "target": "B", "interaction": "pp"}}]
    for elements in ({"nodes": nodes, "edges": edges}, nodes + edges):
        table = read_interactions(write("n.cyjs", json.dumps({"elements": elements})))
        assert pairs(table) == [("A", "B")]
        assert table.records["interaction_type"][0] == "pp"


def test_node_attribute_as_identifier(write):
    data = {
        "nodes": [{"id": 1, "symbol": "TPX"}, {"id": 2, "symbol": "MDX"}],
        "links": [{"source": 1, "target": 2}],
    }
    path = write("n.json", json.dumps(data))
    assert pairs(read_interactions(path, id_attribute="symbol")) == [("TPX", "MDX")]
    with pytest.raises(InputError, match="no attribute"):
        read_interactions(path, id_attribute="nope")


def test_identifier_attribute_must_be_unique():
    graph = nx.Graph()
    graph.add_node(1, s="A")
    graph.add_node(2, s="A")
    with pytest.raises(InputError, match="uniquely"):
        table_from_graph(graph, "g", "s")


@pytest.mark.parametrize(
    "text",
    ["{", "[]", '{"nodes": [{"x": 1}], "links": []}', '{"nodes": [], "links": [{"source": 1}]}',
     '{"nodes": 3, "links": []}'],
)  # fmt: skip
def test_bad_json(write, text):
    with pytest.raises(InputError):
        read_interactions(write("n.json", text))


def test_bad_graphml(write):
    with pytest.raises(InputError, match="GRAPHML"):
        read_interactions(write("n.graphml", "<graphml>"))


def test_gzip_and_encoding_errors(tmp_path):
    path = tmp_path / "a.tsv.gz"
    path.write_bytes(gzip.compress(b"source\ttarget\nA\tB\n"))
    assert pairs(read_interactions(path)) == [("A", "B")]
    path.write_bytes(b"not gzip")
    with pytest.raises(InputError, match="Cannot read"):
        read_interactions(path)
    bad = tmp_path / "b.tsv"
    bad.write_bytes(b"\xff\xfe\x00")
    with pytest.raises(InputError, match="UTF-8"):
        read_interactions(bad)


def test_missing_file_directory_and_unknown_format(tmp_path):
    with pytest.raises(InputError, match="not found"):
        read_interactions(tmp_path / "x.tsv")
    (tmp_path / "d.tsv").mkdir()
    with pytest.raises(InputError, match="directory"):
        read_interactions(tmp_path / "d.tsv")
    with pytest.raises(InputError, match="infer"):
        detect_format(tmp_path / "x.docx")
    with pytest.raises(InputError, match="Unknown input format"):
        read_interactions(tmp_path / "x.tsv", "xls")


def test_expression_orientation(write):
    rows = read_expression(write("e.tsv", "gene\tS1\tS2\nA\t1\tNA\nB\t3\t4\n"))
    columns = read_expression(write("e.csv", "sample,A,B\nS1,1,3\nS2,NA,4\n"), genes_as="columns")
    assert list(rows.values.index) == list(columns.values.index) == ["A", "B"]
    assert rows.values.equals(columns.values)


def test_expression_infinite_values_are_reported(write):
    matrix = read_expression(write("e.tsv", "gene\tS1\tS2\nA\tinf\t2\n"))
    assert matrix.values.isna().sum().sum() == 1
    assert matrix.issues[0].code == "infinite_expression"


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("g\tS1\nA\tx\n", "not a number"),
        ("g\tS1\nA\t1\nA\t2\n", "duplicated gene"),
        ("g\tS1\nA\t1\t2\n", "line 2"),
        ("g\nA\n", "at least one value"),
        ("g\tS1\nNA\t1\n", "empty gene"),
    ],
)
def test_expression_errors(write, text, message):
    with pytest.raises(InputError, match=message):
        read_expression(write("e.tsv", text))


def test_expression_arguments(write):
    with pytest.raises(InputError, match="rows"):
        read_expression(write("e.tsv", "g\tS\nA\t1\n"), genes_as="auto")
    with pytest.raises(InputError, match="CSV or TSV"):
        read_expression(write("e.json", "{}"))


def test_gene_list(write):
    assert read_gene_list(write("g.txt", "A\n#x\n\nB\nA\n")) == ["A", "B"]
    with pytest.raises(InputError):
        read_gene_list(write("e.txt", "#\n"))
