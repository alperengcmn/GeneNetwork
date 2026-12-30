"""Render HTML and Markdown reports from the JSON results document.

Reports are built from the document alone, so they can be rendered again later from
``results.json`` without repeating the analysis.
"""

from __future__ import annotations

import base64
import json
import math
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

from jinja2 import Environment, PackageLoader, StrictUndefined

from genenetwork.utils import ConfigError, InputError, dump_json, to_jsonable

REPORT_FORMATS = ("html", "markdown", "json")
MAX_ROWS = 25

STATISTIC_LABELS = {
    "nodes": "Genes", "edges": "Edges", "self_loops": "Self-interactions",
    "isolated_nodes": "Isolated genes", "density": "Density", "average_degree": "Average degree",
    "median_degree": "Median degree", "max_degree": "Maximum degree",
    "connected_components": "Connected components",
    "largest_component_nodes": "Genes in the largest component",
    "largest_component_fraction": "Share in the largest component",
    "average_clustering": "Average clustering coefficient", "transitivity": "Transitivity",
    "degree_assortativity": "Degree assortativity",
    "strongly_connected_components": "Strongly connected components",
    "largest_strong_component_nodes": "Genes in the largest strong component",
    "reciprocity": "Reciprocity", "is_acyclic": "Acyclic", "diameter": "Diameter",
    "removed": "Removed", "strategy": "Strategy", "robustness_index": "Robustness index",
    "initial_lcc_fraction": "Initial share in largest component",
    "fraction_removed_to_halve_lcc": "Share removed to halve it",
    "final_lcc_fraction": "Final share", "pagerank": "PageRank", "k_core": "k-core",
    "p_value": "p-value", "q_value": "Adjusted p", "p_adjusted": "Adjusted p", "term_id": "Term",
    "term_name": "Name", "gene_a": "Gene A", "gene_b": "Gene B", "kind": "Network kind",
    "average_shortest_path_length": "Average shortest path length", "path_scope": "Path scope",
}  # fmt: skip
COMPARISON_LABELS = {
    "nodes_first": "Genes in first", "nodes_second": "Genes in second", "shared_nodes": "Shared genes",
    "unique_nodes_first": "Genes only in first", "unique_nodes_second": "Genes only in second",
    "node_jaccard": "Gene Jaccard", "edges_first": "Edges in first", "edges_second": "Edges in second",
    "shared_edges": "Shared edges", "unique_edges_first": "Edges only in first",
    "unique_edges_second": "Edges only in second", "edge_jaccard": "Edge Jaccard",
    "edge_jaccard_shared_nodes": "Edge Jaccard among shared genes",
    "edge_overlap_coefficient": "Edge overlap coefficient",
    "degree_ks_distance": "Degree distribution KS distance",
    "degree_wasserstein": "Degree distribution Wasserstein distance",
    "mean_degree_difference": "Mean degree difference (second - first)",
    "shared_edge_weight_spearman": "Weight correlation on shared edges (Spearman)",
    "shared_edges_with_opposite_sign": "Shared edges with opposite sign",
    "community_algorithm": "Community algorithm", "community_ari": "Module agreement (ARI)",
    "community_nmi": "Module agreement (NMI)",
}  # fmt: skip
FIGURE_CAPTIONS = {
    "network": "Node size follows degree and edge width follows weight.",
    "evidence": "Edge style shows the primary evidence class of each edge.",
    "degree_distribution": "Observed degrees. No power law was fitted or assumed.",
    "centrality": "Agreement between centrality metrics and profile of the leading genes. Grey: undefined.",
    "hubs": "Hub candidates with their direct neighbours.",
    "communities": "Modules by topology only; no function is implied.",
    "modularity": "Edges ordered by module and the contribution of each module to modularity.",
    "coexpression_heatmap": "Pairwise correlations, ordered by average-linkage clustering.",
    "correlation_distribution": "All tested pairs and the pairs kept in the network.",
    "robustness": "Computational perturbation simulation with random and targeted removal.",
    "comparison": "Shared and unique genes and edges. J is the Jaccard index.",
    "enrichment": "Terms that pass the adjusted p-value threshold.",
}
REFERENCES = {
    "betweenness": "Brandes U (2001) A faster algorithm for betweenness centrality. Journal of "
    "Mathematical Sociology 25(2):163-177. doi:10.1080/0022250X.2001.9990249",
    "harmonic": "Boldi P, Vigna S (2014) Axioms for centrality. Internet Mathematics "
    "10(3-4):222-262. doi:10.1080/15427951.2013.865686",
    "louvain": "Blondel VD et al. (2008) Fast unfolding of communities in large networks. Journal of "
    "Statistical Mechanics P10008. doi:10.1088/1742-5468/2008/10/P10008",
    "leiden": "Traag VA, Waltman L, van Eck NJ (2019) From Louvain to Leiden: guaranteeing "
    "well-connected communities. Scientific Reports 9:5233. doi:10.1038/s41598-019-41695-z",
    "greedy": "Clauset A, Newman MEJ, Moore C (2004) Finding community structure in very large "
    "networks. Physical Review E 70:066111. doi:10.1103/PhysRevE.70.066111",
    "resolution": "Fortunato S, Barthélemy M (2007) Resolution limit in community detection. PNAS "
    "104(1):36-41. doi:10.1073/pnas.0605965104",
    "bh": "Benjamini Y, Hochberg Y (1995) Controlling the false discovery rate. Journal of the Royal "
    "Statistical Society B 57(1):289-300. doi:10.1111/j.2517-6161.1995.tb02031.x",
    "by": "Benjamini Y, Yekutieli D (2001) The control of the false discovery rate in multiple "
    "testing under dependency. Annals of Statistics 29(4):1165-1188. doi:10.1214/aos/1013699998",
    "robustness": "Schneider CM et al. (2011) Mitigation of malicious attacks on networks. PNAS "
    "108(10):3838-3841. doi:10.1073/pnas.1009440108",
    "fragmentation": "Borgatti SP (2006) Identifying sets of key players in a social network. "
    "Computational and Mathematical Organization Theory 12:21-34. doi:10.1007/s10588-006-7084-x",
    "networkx": "Hagberg AA, Schult DA, Swart PJ (2008) Exploring network structure, dynamics, and "
    "function using NetworkX. Proceedings of the 7th Python in Science Conference, 11-15. "
    "doi:10.25080/TCWV9851",
}  # fmt: skip


def format_value(value: Any) -> str:
    """Format a value for people: short numbers and an explicit marker for missing values."""
    if value is None or (isinstance(value, float) and not math.isfinite(value)):
        return "not defined"
    if isinstance(value, bool):
        return "yes" if value else "no"
    if isinstance(value, int):
        return f"{value:,}"
    if isinstance(value, float):
        if value == 0:
            return "0"
        if value.is_integer() and abs(value) < 1e6:
            return f"{int(value):,}"
        return f"{value:.2e}" if abs(value) < 1e-3 or abs(value) >= 1e6 else f"{value:.4g}"
    if isinstance(value, (list, tuple)):
        return ", ".join(format_value(item) for item in value) or "none"
    return str(value)


def _label(key: str) -> str:
    if key.endswith("_rank_spearman"):
        return f"{_label(key.removesuffix('_rank_spearman'))} rank correlation (Spearman)"
    return STATISTIC_LABELS.get(key) or COMPARISON_LABELS.get(key) or key.replace("_", " ").capitalize()


def interpretation(document: Mapping[str, Any]) -> list[str]:
    """Describe the results in sentences that claim no more than the numbers show."""
    stats = document["statistics"] or {}
    network = document["network"]
    text: list[str] = []
    if stats:
        direction = "directed" if network["directed"] else "undirected"
        text.append(
            f"The {direction} network has {stats['nodes']:,} genes and {stats['edges']:,} edges. "
            + (
                "All genes belong to one connected component."
                if stats["connected_components"] == 1
                else f"It has {stats['connected_components']:,} connected components; the largest "
                f"holds {100 * (stats['largest_component_fraction'] or 0):.0f}% of the genes."
            )
        )
        clustering, density = stats["average_clustering"], stats["density"]
        if clustering and density:
            text.append(
                f"The average clustering coefficient is {clustering:.3f} and the density {density:.3f}. "
                + (
                    "Neighbours of a gene are connected more often than two random genes."
                    if clustering > density
                    else "Neighbours of a gene are not connected more often than two random genes."
                )
            )
    hubs = document["hubs"]
    if hubs and hubs["candidates"]:
        names = ", ".join(row["gene"] for row in hubs["candidates"][:5])
        text.append(
            f"The highest-ranked hub candidates are {names}. This describes their position in this "
            "network. It is not evidence of biological importance, which needs independent data."
        )
    communities = document["communities"]
    if communities and communities["modularity"] is not None:
        sentence = (
            f"{communities['algorithm'].capitalize()} found {communities['count']} "
            f"module{'s' if communities['count'] != 1 else ''} with modularity "
            f"{round(communities['modularity'], 3) + 0.0:.3f}."
        )
        stability = communities["stability"]
        if stability:
            ari = stability["mean_pairwise_ari"]
            level = "stable" if ari >= 0.9 else "moderately stable" if ari >= 0.7 else "unstable"
            sentence += (
                f" Across {stability['runs']} runs the mean adjusted Rand index was {ari:.2f}, so "
                f"the partition is {level}."
            )
        text.append(sentence)
    coexpression = document["coexpression"]
    if coexpression:
        summary = coexpression["summary"]
        text.append(
            f"{summary['significant_associations']:,} of {summary['pairs_tested']:,} tested gene "
            f"pairs passed |r| ≥ {summary['threshold']:g} and adjusted p ≤ {summary['alpha']:g} "
            f"({summary['positive_associations']:,} positive, {summary['negative_associations']:,} "
            "negative). These are statistical associations, not interactions."
        )
    robustness = document["robustness"]
    if robustness:
        index = {row["strategy"]: row["robustness_index"] for row in robustness["summary"]}
        targeted = [index[k] for k in ("degree", "betweenness") if k in index]
        if "random_nodes" in index and targeted:
            gap = index["random_nodes"] - min(targeted)
            text.append(
                f"In the simulations the robustness index was {index['random_nodes']:.3f} for random "
                f"and {min(targeted):.3f} for the most damaging targeted node removal. "
                + (
                    "Connectivity depends more on a few central nodes than on typical ones."
                    if gap > 0.05
                    else "Targeted removal was not clearly more damaging than random removal."
                )
            )
    for item in document["comparisons"] or []:
        summary = item["summary"]
        if summary["edge_jaccard"] is not None:
            text.append(
                f"{item['first']} and {item['second']} share {summary['shared_edges']:,} edges "
                f"(Jaccard {summary['edge_jaccard']:.3f}) and {summary['shared_nodes']:,} genes "
                f"(Jaccard {summary['node_jaccard']:.3f})."
            )
    enrichment = document["enrichment"]
    if enrichment:
        count = enrichment["significant_count"]
        text.append(
            f"{count} module-term pairs are significant after correction. They describe "
            "over-represented annotations, not proven module functions."
            if count
            else "No term is significant after correction, so no module is given a function."
        )
    return text


def references(document: Mapping[str, Any]) -> list[str]:
    """Return the references for the methods that were actually used."""
    keys = ["networkx"]
    if document["centrality"]:
        keys += [m for m in ("betweenness", "harmonic") if m in document["centrality"]["metrics"]]
    if document["communities"]:
        algorithm = document["communities"]["algorithm"]
        keys += [algorithm, "resolution"] if algorithm != "components" else []
    corrections = {
        section["summary"]["correction"] if "summary" in section else section["parameters"].get("correction")
        for section in (document["coexpression"], document["enrichment"])
        if section
    }
    keys += [key for key in ("bh", "by") if key in corrections]
    if document["robustness"]:
        keys += ["robustness", "fragmentation"]
    return sorted(REFERENCES[key] for key in keys)


def _sections(document: Mapping[str, Any]) -> dict[str, Any]:
    """Prepare ready-to-print tables shared by both report templates."""
    stats = document["statistics"] or {}
    network = document["network"]
    tables: dict[str, Any] = {
        "parameters": [
            (_label(k), "no filter" if v == [] else format_value(v)) for k, v in network["parameters"].items()
        ],
        "dispositions": [
            (k.replace("_", " "), format_value(v)) for k, v in network["record_dispositions"].items()
        ],
        "statistics": [(_label(k), format_value(stats[k])) for k in STATISTIC_LABELS if k in stats],
    }
    if document["centrality"]:
        metrics = document["centrality"]["metrics"]
        rows = sorted(document["centrality"]["table"], key=lambda r: (r.get("degree_rank") or 0, r["gene"]))
        tables["centrality"] = _table(rows, ["gene", *metrics])
    if document["hubs"]:
        columns = ["hub_rank", "gene", "hub_score", *document["hubs"]["metrics"]]
        tables["hubs"] = _table(document["hubs"]["candidates"], columns)
    if document["communities"]:
        columns = [
            "module", "size", "internal_edges", "external_edges", "internal_density",
            "external_density", "conductance", "genes",
        ]  # fmt: skip
        tables["modules"] = _table(document["communities"]["modules"], columns)
    if document["coexpression"]:
        columns = ["gene_a", "gene_b", "correlation", "p_value", "q_value", "samples"]
        tables["associations"] = _table(document["coexpression"]["associations"], columns)
        tables["coexpression"] = [
            (_label(k), format_value(v)) for k, v in document["coexpression"]["summary"].items()
        ]
    if document["robustness"]:
        rows = [
            {**row, "strategy": row["strategy"].replace("_", " ")}
            for row in document["robustness"]["summary"]
        ]
        tables["robustness"] = _table(rows, list(rows[0]))
    if document["comparisons"]:
        tables["comparisons"] = [
            [(_label(k), format_value(v)) for k, v in item["summary"].items()]
            for item in document["comparisons"]
        ]
    if document["enrichment"]:
        columns = [
            "query", "category", "term_id", "term_name", "overlap", "term_size", "enrichment_ratio",
            "p_value", "p_adjusted", "overlap_genes",
        ]  # fmt: skip
        tables["enrichment"] = _table(document["enrichment"]["table"], columns)
    return tables


def _table(rows: Sequence[Mapping[str, Any]], columns: Sequence[str]) -> dict[str, Any]:
    shown = []
    for row in rows[:MAX_ROWS]:
        cells = []
        for column in columns:
            text = format_value(row.get(column))
            if column in {"genes", "overlap_genes"}:
                genes = text.split(";")
                text = ", ".join(genes[:12]) + (f" and {len(genes) - 12} more" if len(genes) > 12 else "")
            cells.append(text)
        shown.append(cells)
    return {
        "columns": [_label(column) for column in columns],
        "rows": shown,
        "total": len(rows),
        "numeric": [any(isinstance(row.get(c), (int, float)) for row in rows[:MAX_ROWS]) for c in columns],
    }


def _environment(autoescape: bool) -> Environment:
    environment = Environment(
        loader=PackageLoader("genenetwork", "templates"),
        autoescape=autoescape,
        undefined=StrictUndefined,
        trim_blocks=True,
        lstrip_blocks=True,
    )
    environment.filters["show"] = format_value
    environment.filters["cell"] = lambda text: str(text).replace("|", "\\|").replace("\n", " ")
    return environment


def _figures(document: Mapping[str, Any], root: Path, embed: bool) -> list[dict[str, Any]]:
    figures = []
    for item in document["figures"]:
        files = item["files"]
        source = next((name for name in files if name.endswith(".png")), None)
        link = source
        if embed and source:
            path = root / source
            if not path.is_file():
                raise InputError(f"Figure not found: {path}")
            link = f"data:image/png;base64,{base64.b64encode(path.read_bytes()).decode()}"
        figures.append({**item, "image": link, "caption": FIGURE_CAPTIONS.get(item["id"], "")})
    return figures


def render_html(document: Mapping[str, Any], root: Path) -> str:
    """Return a self-contained HTML report. Figure paths are relative to ``root``."""
    template = _environment(True).get_template("report.html")
    return template.render(
        doc=document, tables=_sections(document), figures=_figures(document, root, True),
        interpretation=interpretation(document), references=references(document),
    )  # fmt: skip


def render_markdown(document: Mapping[str, Any]) -> str:
    """Return the Markdown report with linked figures."""
    template = _environment(False).get_template("report.md")
    text = template.render(
        doc=document, tables=_sections(document), figures=_figures(document, Path(), False),
        interpretation=interpretation(document), references=references(document),
    )  # fmt: skip
    lines: list[str] = []
    for line in text.splitlines():
        if line.strip() or (lines and lines[-1]):
            lines.append(line.rstrip())
    return "\n".join(lines).strip() + "\n"


def parse_formats(names: Sequence[str]) -> list[str]:
    """Expand ``all`` and reject unknown report formats."""
    wanted = [name.strip().lower() for name in names if name.strip()]
    wanted = ["markdown" if name == "md" else name for name in wanted]
    if not wanted or "all" in wanted:
        return list(REPORT_FORMATS)
    unknown = sorted(set(wanted) - set(REPORT_FORMATS))
    if unknown:
        raise ConfigError(
            f"Unknown report formats: {', '.join(unknown)}. Choose from {', '.join(REPORT_FORMATS)}."
        )
    return [name for name in REPORT_FORMATS if name in wanted]


def write_reports(
    document: Mapping[str, Any], directory: Path, formats: Sequence[str] = REPORT_FORMATS,
    root: Path | None = None,
) -> list[Path]:  # fmt: skip
    """Write the selected reports. ``root`` is where figure paths start."""
    directory.mkdir(parents=True, exist_ok=True)
    clean: dict[str, Any] = to_jsonable(document)
    paths = []
    for kind in parse_formats(formats):
        if kind == "json":
            path = directory / "results.json"
            dump_json(clean, path)
        elif kind == "html":
            path = directory / "report.html"
            path.write_text(render_html(clean, root or directory), encoding="utf-8")
        else:
            path = directory / "report.md"
            path.write_text(render_markdown(clean), encoding="utf-8")
        paths.append(path)
    return paths


def load_document(path: Path) -> dict[str, Any]:
    """Read a results document written by :func:`write_reports`."""
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise InputError(f"Cannot read {path}: {exc}") from exc
    if not isinstance(data, dict) or "schema_version" not in data or "network" not in data:
        raise InputError(f"{path.name} is not a GeneNetwork results file.")
    return data
