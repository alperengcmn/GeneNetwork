"""End-to-end tests of the command line on the example data."""

import importlib.util
import json
import os
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest
from conftest import DATA
from typer.testing import CliRunner

from genenetwork import __version__, cli, integrations
from genenetwork.cli import app

CONTROL = str(DATA / "example_interactions/control.tsv")
TREATED = str(DATA / "example_interactions/treated.tsv")
REGULATORY = str(DATA / "example_interactions/regulatory.tsv")
EXPRESSION = str(DATA / "example_expression/expression.tsv")
ANNOTATIONS = str(DATA / "example_metadata/annotations.tsv")
METADATA = str(DATA / "example_metadata/genes.tsv")
runner = CliRunner()


def run(*args, code=0):
    result = runner.invoke(app, [str(a) for a in args])
    assert result.exit_code == code, result.output
    return result


@pytest.fixture
def quick(write):
    return write("quick.yaml", "output: {dpi: 60, figure_formats: [png]}\nrobustness: {replicates: 3}\n")


@pytest.fixture(scope="module")
def full(tmp_path_factory):
    root = tmp_path_factory.mktemp("full")
    config = root / "c.yaml"
    config.write_text("output: {dpi: 60}\nrobustness: {replicates: 5}\n")
    out = root / "out"
    run(
        "analyze", "--input", CONTROL, "--output", out, "--network-type", "undirected", "--confidence", 0.4,
        "--centrality", "all", "--format", "all", "--metadata", METADATA, "--expression", EXPRESSION,
        "--annotations", ANNOTATIONS, "--annotation-version", "sim-1", "--compare-with", TREATED,
        "--config", config, "--organism", "synthetic", "--condition", "control",
    )  # fmt: skip
    return out


def test_version_and_help():
    assert __version__ in run("--version").output
    text = run("--help").output
    for name in ("analyze", "build", "centrality", "communities", "coexpression", "robustness", "compare",
                 "enrich", "visualize", "report", "fetch-string"):  # fmt: skip
        assert name in text


def test_full_analysis_creates_every_figure_and_report(full):
    data = json.loads((full / "results.json").read_text(encoding="utf-8"))
    expected = {
        "network", "evidence", "degree_distribution", "centrality", "hubs", "communities", "modularity",
        "coexpression_heatmap", "correlation_distribution", "robustness", "comparison", "enrichment",
    }  # fmt: skip
    if importlib.util.find_spec("plotly"):
        expected.add("interactive")
        assert data["skipped"] == {}
    assert {figure["id"] for figure in data["figures"]} == expected
    for figure in data["figures"]:
        for name in figure["files"]:
            assert (full / name).stat().st_size > 1000
    assert "data:image/png;base64" in (full / "report.html").read_text(encoding="utf-8")
    assert "figures/network.png" in (full / "report.md").read_text(encoding="utf-8")
    assert data["nodes"][0]["description"]


def test_full_analysis_accounts_for_every_input_line(full):
    audit = pd.read_csv(full / "tables/record_audit.tsv", sep="\t")
    lines = Path(CONTROL).read_text(encoding="utf-8").splitlines()
    assert len(audit) == len(lines) - 1
    assert audit["disposition"].str.startswith("not usable").sum() == 1


def test_planted_structure_is_found(full):
    data = json.loads((full / "results.json").read_text(encoding="utf-8"))
    leading = [row["gene"] for row in data["hubs"]["candidates"][:4]]
    assert sorted(leading) == ["SYN001", "SYN019", "SYN034", "SYN046"]
    terms = {row["term_id"] for row in data["enrichment"]["table"]}
    assert terms == {"SIM:0001", "SIM:0002", "SIM:0003"}


def test_analysis_is_reproducible(tmp_path, monkeypatch, quick):
    monkeypatch.setenv("SOURCE_DATE_EPOCH", "1000000000")
    monkeypatch.setattr(cli, "_command", lambda: "test")
    for name, threads in (("a", 1), ("b", 2)):
        run("analyze", "-i", CONTROL, "-o", tmp_path / name, "--config", quick, "--threads", threads)
    files = sorted(p.relative_to(tmp_path / "a") for p in (tmp_path / "a").rglob("*") if p.is_file())
    assert len(files) > 25
    for name in files:
        first, second = (tmp_path / "a" / name).read_bytes(), (tmp_path / "b" / name).read_bytes()
        if name.name in {"results.json"}:
            first, second = (json.loads(x) for x in (first, second))
            first["configuration"].pop("threads")
            second["configuration"].pop("threads")
        assert first == second, name


def test_results_do_not_depend_on_the_python_hash_seed(tmp_path, quick):
    documents = set()
    for seed in ("1", "2"):
        out = tmp_path / seed
        command = [sys.executable, "-m", "genenetwork", "analyze", "-i", CONTROL, "-o", str(out)]
        command += ["--config", str(quick), "--compare-with", TREATED, "--expression", EXPRESSION]
        environment = {**os.environ, "PYTHONHASHSEED": seed, "SOURCE_DATE_EPOCH": "0"}
        subprocess.run([*command, "--no-figures"], env=environment, check=True, capture_output=True)
        documents.add((out / "results.json").read_text(encoding="utf-8").replace(str(out), "OUT"))
    assert len(documents) == 1


def test_expression_only_analysis(tmp_path, quick):
    out = tmp_path / "o"
    run("analyze", "--expression", EXPRESSION, "-o", out, "--config", quick, "--no-robustness",
        "--no-figures", "--format", "json", "--metadata", METADATA)  # fmt: skip
    data = json.loads((out / "results.json").read_text(encoding="utf-8"))
    assert data["network"]["kind"] == "coexpression"
    assert data["skipped"]["robustness"] == "Not requested."
    assert not (out / "report.html").exists()


def test_background_file(tmp_path, quick, write):
    genes = write("bg.txt", "\n".join(pd.read_csv(METADATA, sep="\t")["gene"]))
    run("analyze", "-i", CONTROL, "-o", tmp_path / "o", "--config", quick, "--no-robustness",
        "--no-figures", "--annotations", ANNOTATIONS, "--background", genes)  # fmt: skip
    assert (tmp_path / "o/tables/enrichment.tsv").exists()


def test_report_command(full, tmp_path):
    run("report", "--input", full / "results.json", "-o", tmp_path / "again")
    assert (tmp_path / "again/report.html").read_bytes() == (full / "report.html").read_bytes()


def test_build_merges_and_exports(tmp_path):
    result = run("build", "-i", CONTROL, "-i", TREATED, "-o", tmp_path / "o")
    assert "merged" in result.output
    assert (tmp_path / "o/merged.graphml").exists()
    assert (tmp_path / "o/tables/record_audit.tsv").exists()
    run("build", "-i", tmp_path / "o/merged.graphml", "-o", tmp_path / "p", "--format", "sif")
    assert (tmp_path / "p/merged.sif").exists()


def test_centrality_command(tmp_path):
    out = tmp_path / "o"
    result = run("centrality", "-i", REGULATORY, "-o", out, "--centrality", "degree,pagerank", "--top", 3)
    assert "not proof" in result.output
    assert "strongly connected" in result.output
    assert (out / "hub_ranking.tsv").exists()


def test_communities_command(tmp_path):
    result = run("communities", "-i", REGULATORY, "-o", tmp_path / "o", "--resolution", 1.2)
    assert "modularity" in result.output
    assert "adjusted Rand" in result.output
    run("communities", "-i", CONTROL, "-o", tmp_path / "p", "--algorithm", "components")


def test_coexpression_command(tmp_path, quick):
    out = tmp_path / "o"
    result = run("coexpression", "-i", EXPRESSION, "-o", out, "--config", quick, "--method", "spearman",
                 "--threshold", 0.6, "--top-variable", 30)  # fmt: skip
    assert "not evidence of direct interaction" in result.output
    reasons = pd.read_csv(out / "excluded_genes.tsv", sep="\t").set_index("gene")["reason"]
    assert reasons["CONST01"] == "constant expression"


def test_robustness_command(tmp_path, quick):
    out = tmp_path / "o"
    result = run("robustness", "-i", CONTROL, "-o", out, "--config", quick, "--steps", 5, "--strategy",
                 "degree", "--remove", "SYN001,SYN019")  # fmt: skip
    assert "not a knockout prediction" in result.output
    assert json.loads((out / "gene_removal.json").read_text())["removed_genes"] == ["SYN001", "SYN019"]


def test_compare_command(tmp_path, quick, write):
    run("compare", "-i", CONTROL, "-i", TREATED, "-o", tmp_path / "o", "--condition", "control",
        "--condition", "treated", "--label", "a", "--label", "b", "--config", quick)  # fmt: skip
    data = json.loads((tmp_path / "o/comparison.json").read_text())
    assert data[0]["summary"]["shared_nodes"] == 51
    assert (tmp_path / "o/comparison_a_vs_b_edges.tsv").exists()
    genes = pd.read_csv(METADATA, sep="\t")["gene"]
    node_map = write("map.tsv", "a\tb\n" + "\n".join(f"{g}\t{g}" for g in genes))
    run("compare", "-i", CONTROL, "-i", TREATED, "-o", tmp_path / "p", "--organism", "x", "--organism", "y",
        "--node-map", node_map, "--config", quick)  # fmt: skip


def test_enrich_command(full, tmp_path, quick, write):
    modules = full / "tables/module_membership.tsv"
    background = write("bg.txt", "\n".join(pd.read_csv(modules, sep="\t")["gene"]))
    result = run("enrich", "--modules", modules, "--annotations", ANNOTATIONS, "--background", background,
                 "-o", tmp_path / "o", "--config", quick)  # fmt: skip
    assert "3 significant terms" in result.output
    genes = write("g.txt", "SYN001\nSYN002\n")
    result = run("enrich", "--genes", genes, "--annotations", ANNOTATIONS, "--background", background,
                 "-o", tmp_path / "p")  # fmt: skip
    assert "0 significant terms" in result.output
    export = write("e.txt", "Term\tOverlap\tP-value\tAdjusted P-value\tGenes\nd\t3/40\t0.001\t0.01\tA\n")
    run("enrich", "--results", export, "-o", tmp_path / "q", "--config", quick)


def test_enrich_online_is_explicit(tmp_path, monkeypatch, write, quick):
    genes = write("g.txt", "A\nB\n")
    from test_integrations import answer

    body = answer()
    body["meta"]["genes_metadata"]["query"] = {"genes": body["meta"]["genes_metadata"]["query"]["M1"]}
    body["result"][0]["query"] = "genes"
    original = integrations.gprofiler_enrichment
    monkeypatch.setattr(
        integrations, "gprofiler_enrichment",
        lambda *a: original(*a, fetch=lambda *b: json.dumps(body).encode()),
    )  # fmt: skip
    result = run("enrich", "--genes", genes, "--gprofiler", "--organism", "hsapiens", "-o", tmp_path / "o",
                 "--config", quick)  # fmt: skip
    assert "Sending gene identifiers" in result.output


def test_fetch_string_command(tmp_path, monkeypatch, write):
    def fake(genes, species, output, score, network):
        output.write_text("x")
        return {"version": "12.5"}

    monkeypatch.setattr(integrations, "fetch_string_network", fake)
    genes, out = write("g.txt", "A\n"), tmp_path / "s/string.tsv"
    result = run("fetch-string", "--genes", genes, "--species", 9606, "-o", out)
    assert "STRING 12.5" in result.output
    assert (tmp_path / "s/string.provenance.json").exists()
    assert (
        "not overwritten"
        in run("fetch-string", "--genes", genes, "--species", 9606, "-o", out, code=1).output
    )


def test_visualize_command(tmp_path, quick):
    result = run("visualize", "-i", REGULATORY, "-o", tmp_path / "o", "--config", quick)
    assert (tmp_path / "o/network.png").exists()
    assert "Figure: Interaction network" in result.output
    lonely = tmp_path / "l.sif"
    lonely.write_text("A\nB\n")
    result = run("visualize", "-i", lonely, "-o", tmp_path / "p", "--config", quick)
    assert "Not drawn, evidence" in result.output


def test_missing_optional_dependencies_do_not_stop_the_analysis(tmp_path, monkeypatch, quick):
    monkeypatch.setitem(sys.modules, "igraph", None)
    monkeypatch.setitem(sys.modules, "plotly.graph_objects", None)
    out = tmp_path / "o"
    run("analyze", "-i", CONTROL, "-o", out, "--config", quick, "--algorithm", "leiden", "--no-robustness")
    data = json.loads((out / "results.json").read_text(encoding="utf-8"))
    assert "python-igraph" in data["skipped"]["communities"]
    assert "Plotly" in data["skipped"]["figure:interactive"]


ERRORS = [
    (["analyze", "-o", "{o}"], "Give --input"),
    (["analyze", "-i", "nope.tsv", "-o", "{o}"], "not found"),
    (["analyze", "-i", CONTROL, "-o", "{o}", "--centrality", "fame"], "Unknown centrality"),
    (["analyze", "-i", CONTROL, "-o", "{o}", "--format", "pdf"], "Unknown report"),
    (["analyze", "-i", CONTROL, "-o", "{o}", "--confidence", "3"], "between 0 and 1"),
    (["analyze", "-i", CONTROL, "-o", str(DATA)], "inside the output directory"),
    (["analyze", "-i", CONTROL, "-o", "{o}", "--column", "x"], "name=column"),
    (["compare", "-i", CONTROL, "-o", "{o}"], "at least two"),
    (["compare", "-i", CONTROL, "-i", TREATED, "-o", "{o}", "--label", "a"], "once for every"),
    (
        ["compare", "-i", CONTROL, "-i", TREATED, "-i", REGULATORY, "-o", "{o}", "--node-map", "x"],
        "exactly two",
    ),
    (["compare", "-i", CONTROL, "-i", REGULATORY, "-o", "{o}"], "defined differently"),
    (["enrich", "-o", "{o}"], "Choose one"),
    (["enrich", "-o", "{o}", "--annotations", ANNOTATIONS], "Give either"),
    (["enrich", "-o", "{o}", "--annotations", ANNOTATIONS, "--genes", METADATA], "needs --background"),
    (["enrich", "-o", "{o}", "--gprofiler", "--genes", METADATA], "needs --organism"),
    (["enrich", "-o", "{o}", "--gprofiler", "--modules", METADATA], "gene and module"),
    (["report", "-i", METADATA, "-o", "{o}"], "Cannot read"),
]


@pytest.mark.parametrize(("args", "message"), ERRORS)
def test_errors_exit_with_code_one(tmp_path, args, message):
    result = run(*[a.replace("{o}", str(tmp_path / "o")) for a in args], code=1)
    assert message in " ".join(result.output.split())
    assert "Traceback" not in result.output


def test_usage_and_file_errors(tmp_path, write):
    run("analyze", "--unknown", code=2)
    run("nonsense", code=2)
    blocked = write("file", "x")
    assert "File error" in run("build", "-i", CONTROL, "-o", blocked, code=1).output


def test_entry_point(monkeypatch, capsys):
    monkeypatch.setattr(sys, "argv", ["genenetwork", "--version"])
    with pytest.raises(SystemExit) as stop:
        cli.main()
    assert stop.value.code == 0
    assert cli._command() == "genenetwork --version"
