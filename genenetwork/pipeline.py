"""Run complete analyses. This is the only module that connects all the others."""

from __future__ import annotations

import platform
from collections import Counter
from collections.abc import Callable, Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from importlib import metadata as importlib_metadata
from pathlib import Path
from typing import Any

import pandas as pd

from genenetwork import __version__, visualization
from genenetwork.centrality import CentralityResult, centrality_analysis, parse_metrics
from genenetwork.coexpression import CoexpressionResult, coexpression_analysis, coexpression_table
from genenetwork.communities import CommunityResult, detect_communities
from genenetwork.comparison import ComparisonResult, comparison_table
from genenetwork.config import Config
from genenetwork.enrichment import AnnotationSet, EnrichmentResult, enrichment_analysis
from genenetwork.hubs import HUB_LABEL, HubResult, identify_hubs
from genenetwork.network_builder import BiologicalNetwork
from genenetwork.parser import ExpressionMatrix
from genenetwork.robustness import RobustnessResult, robustness_analysis
from genenetwork.statistics import degree_distribution, degree_table, network_statistics
from genenetwork.utils import DependencyError, GeneNetworkError, utc_timestamp, write_table

SCHEMA_VERSION = "1.0"
DEPENDENCIES = (
    "networkx", "numpy", "pandas", "scipy", "matplotlib", "seaborn", "jinja2", "typer", "PyYAML",
    "igraph", "plotly",
)  # fmt: skip
Progress = Callable[[str], None]


def _silent(message: str) -> None:
    """Default progress callback."""


@dataclass
class AnalysisResults:
    """Everything that was calculated for one network."""

    network: BiologicalNetwork
    config: Config
    title: str = "GeneNetwork analysis"
    command: str | None = None
    timestamp: str = field(default_factory=utc_timestamp)
    statistics: dict[str, Any] | None = None
    degrees: pd.DataFrame | None = None
    centrality: CentralityResult | None = None
    hubs: HubResult | None = None
    communities: CommunityResult | None = None
    coexpression: CoexpressionResult | None = None
    robustness: RobustnessResult | None = None
    comparisons: list[ComparisonResult] = field(default_factory=list)
    enrichment: EnrichmentResult | None = None
    figures: list[dict[str, Any]] = field(default_factory=list)
    skipped: dict[str, str] = field(default_factory=dict)


def analyze_topology(
    network: BiologicalNetwork, config: Config, robustness: bool = True, progress: Progress = _silent
) -> AnalysisResults:
    """Run statistics, centrality, hubs, communities and robustness.

    An analysis that is undefined for this network is recorded in ``skipped`` with its
    reason; the others continue.
    """
    results = AnalysisResults(network, config)
    progress("Network statistics")
    results.statistics = network_statistics(network, config.statistics.path_limit)
    results.degrees = degree_table(network)
    progress("Centrality")
    # Hubs need their own metrics even when only a few were requested.
    metrics = parse_metrics(config.centrality.metrics)
    needed = [*metrics, *parse_metrics(config.hubs.metrics), "degree"]
    results.centrality = centrality_analysis(
        network, dict.fromkeys(needed), config.centrality.betweenness_samples,
        config.centrality.damping, config.seed, config.threads,
    )  # fmt: skip
    options = config.hubs
    results.hubs = identify_hubs(
        results.centrality, options.metrics,
        None if options.top_fraction is not None else options.top_n,
        options.top_fraction, options.min_degree,
    )  # fmt: skip
    progress("Community detection")
    try:
        results.communities = detect_communities(
            network, config.communities.algorithm, config.communities.resolution, config.seed,
            config.communities.runs,
        )  # fmt: skip
    except DependencyError as exc:
        results.skipped["communities"] = str(exc)
    if robustness:
        progress("Robustness simulations")
        try:
            results.robustness = robustness_analysis(network, config.robustness, config.seed, config.threads)
        except GeneNetworkError as exc:
            results.skipped["robustness"] = str(exc)
    else:
        results.skipped["robustness"] = "Not requested."
    return results


def run_coexpression(
    matrix: ExpressionMatrix, config: Config, name: str = "coexpression",
    organism: str | None = None, condition: str | None = None,
) -> tuple[CoexpressionResult, BiologicalNetwork]:  # fmt: skip
    """Calculate associations and build their network with the network section of the config."""
    from dataclasses import replace

    from genenetwork.network_builder import build_network

    result = coexpression_analysis(matrix, config.coexpression)
    options = replace(
        config.network, network_type="undirected", kind="coexpression", weight_source="auto",
        confidence=0.0, interaction_types=[], evidence_classes=[], evidence_policy="priority",
    )  # fmt: skip
    table = coexpression_table(result, name)
    return result, build_network(table, options, name, organism, condition)


def enrich_modules(
    communities: CommunityResult, annotations: AnnotationSet, background: Iterable[str],
    config: Config, background_label: str = "all genes in the network",
) -> EnrichmentResult:  # fmt: skip
    """Test every module of sufficient size against the annotation."""
    options = config.enrichment
    queries = {
        f"M{number}": group
        for number, group in enumerate(communities.communities, start=1)
        if len(group) >= options.min_module_size
    }
    return enrichment_analysis(
        queries, annotations, background, options.correction, options.alpha,
        options.min_term_size, options.max_term_size, options.scope, background_label,
    )  # fmt: skip


def create_figures(results: AnalysisResults, directory: Path, progress: Progress = _silent) -> None:
    """Draw every figure for which results exist and record why others are missing."""
    network, config = results.network, results.config
    positions = visualization.network_layout(network.topology(), config.seed)
    res = results
    jobs: list[tuple[str, str, bool, Callable[[], Any]]] = [
        ("network", "Interaction network", True,
         lambda: visualization.plot_network(network, positions)),
        ("evidence", "Interaction evidence", True,
         lambda: visualization.plot_evidence(network, positions)),
        ("degree_distribution", "Degree distribution", True,
         lambda: visualization.plot_degree_distribution(network)),
        ("centrality", "Centrality comparison", res.centrality is not None,
         lambda: visualization.plot_centrality(_given(res.centrality), res.hubs)),
        ("hubs", "Hub candidates", res.hubs is not None,
         lambda: visualization.plot_hub_network(network, _given(res.hubs), positions)),
        ("communities", "Network modules", res.communities is not None,
         lambda: visualization.plot_communities(network, _given(res.communities), positions)),
        ("modularity", "Modularity", res.communities is not None,
         lambda: visualization.plot_modularity(network, _given(res.communities))),
        ("coexpression_heatmap", "Co-expression heatmap", res.coexpression is not None,
         lambda: visualization.plot_coexpression_heatmap(_given(res.coexpression))),
        ("correlation_distribution", "Correlation distribution", res.coexpression is not None,
         lambda: visualization.plot_correlation_distribution(_given(res.coexpression))),
        ("robustness", "Robustness curves", res.robustness is not None,
         lambda: visualization.plot_robustness(_given(res.robustness))),
        ("comparison", "Network comparison", bool(res.comparisons),
         lambda: visualization.plot_comparison(res.comparisons)),
        ("enrichment", "Enriched terms", res.enrichment is not None,
         lambda: visualization.plot_enrichment(_given(res.enrichment))),
    ]  # fmt: skip
    for name, title, available, draw in jobs:
        if not available:
            continue
        progress(f"Figure: {title}")
        try:
            figure = draw()
        except GeneNetworkError as exc:
            results.skipped[f"figure:{name}"] = str(exc)
            continue
        paths = visualization.save_figure(
            figure, directory, name, config.output.figure_formats, config.output.dpi
        )
        results.figures.append(
            {"id": name, "title": title, "files": [f"{directory.name}/{p.name}" for p in paths]}
        )
    if config.output.interactive:
        path = directory / "network_interactive.html"
        try:
            visualization.write_interactive_network(
                network, positions, path, results.communities, results.centrality
            )
        except GeneNetworkError as exc:
            results.skipped["figure:interactive"] = str(exc)
        else:
            results.figures.append(
                {
                    "id": "interactive",
                    "title": "Interactive network",
                    "files": [f"{directory.name}/{path.name}"],
                }
            )


def _given(value: Any) -> Any:
    """Narrow an optional result inside a deferred figure call."""
    assert value is not None
    return value


def software_metadata() -> dict[str, Any]:
    """Return versions needed to repeat the analysis."""
    versions: dict[str, str | None] = {}
    for name in DEPENDENCIES:
        try:
            versions[name] = importlib_metadata.version(name)
        except importlib_metadata.PackageNotFoundError:
            versions[name] = None
    return {
        "name": "GeneNetwork",
        "version": __version__,
        "python": platform.python_version(),
        "platform": platform.system(),
        "dependencies": versions,
    }


def limitations(results: AnalysisResults) -> list[str]:
    """Return the limitations that apply to this particular analysis."""
    network = results.network
    classes = Counter(
        str(d.get("evidence_class", "unspecified")) for _, _, d in network.graph.edges(data=True)
    )
    text = [
        "Edges are reported associations. Network position does not show causality, biological "
        "importance or essentiality.",
        "Interaction data are incomplete and biased towards well-studied genes, which raises the "
        "degree of those genes.",
    ]
    if classes.get("correlation"):
        text.append(
            f"Edges that rest on correlation: {classes['correlation']}. Co-expression does not show "
            "physical binding, regulation or its direction, and can come from cell composition, "
            "batch effects or shared upstream causes."
        )
    if classes.get("predicted"):
        text.append(f"Edges that are computational predictions: {classes['predicted']}.")
    if classes.get("unspecified"):
        text.append(f"Edges without a recognisable evidence class: {classes['unspecified']}.")
    if results.communities is not None:
        text.append(
            "Modules are topological groups. Modularity has a resolution limit and can merge small "
            "groups; a module has no biological function until enrichment supports one."
        )
    if results.robustness is not None:
        text.append(
            "Robustness curves are computational perturbation simulations. They ignore dosage, "
            "compensation and dynamics and do not predict knockout phenotypes."
        )
    if results.enrichment is not None:
        text.append(
            "Enrichment depends on the background, the annotation version and the module "
            "boundaries. Terms overlap, so significant terms are not independent findings."
        )
    if results.comparisons:
        text.append(
            "Differences between networks can come from coverage, thresholds or sample size as "
            "well as from biology."
        )
    return text


def results_document(results: AnalysisResults) -> dict[str, Any]:
    """Assemble the JSON document from which all reports are rendered."""
    network = results.network
    issues = Counter((i.severity, i.code) for i in network.issues)
    first: dict[tuple[str, str], str] = {}
    for issue in network.issues:
        first.setdefault((issue.severity, issue.code), issue.message)
    order = {"error": 0, "warning": 1, "info": 2}
    document: dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "software": software_metadata(),
        "analysis": {
            "title": results.title,
            "timestamp": results.timestamp,
            "command": results.command,
            "seed": results.config.seed,
        },
        "inputs": network.inputs,
        "network": {
            "name": network.name,
            "kind": network.kind,
            "directed": network.directed,
            "weighted": network.weighted,
            "organism": network.organism,
            "condition": network.condition,
            "parameters": network.parameters,
            "record_dispositions": network.disposition_counts(),
            "issues": [
                {"severity": s, "code": c, "count": n, "example": first[(s, c)]}
                for (s, c), n in sorted(issues.items(), key=lambda x: (order[x[0][0]], x[0][1]))
            ],
        },
        "statistics": results.statistics,
        "degree_distribution": degree_distribution(network),
        "nodes": network.node_table(),
        "edges": network.edge_table(),
        "degrees": results.degrees,
        "centrality": None,
        "hubs": None,
        "communities": None,
        "coexpression": None,
        "robustness": None,
        "comparisons": None,
        "enrichment": None,
        "figures": results.figures,
        "skipped": results.skipped,
        "limitations": limitations(results),
        "configuration": results.config.to_dict(),
    }
    if results.centrality is not None:
        document["centrality"] = {
            "metrics": results.centrality.metrics,
            "notes": results.centrality.notes,
            "table": results.centrality.table,
        }
    if results.hubs is not None:
        document["hubs"] = {
            "label": HUB_LABEL,
            "criterion": results.hubs.criterion,
            "metrics": results.hubs.metrics,
            "notes": results.hubs.notes,
            "candidates": results.hubs.candidates,
        }
    if results.communities is not None:
        found = results.communities
        document["communities"] = {
            "algorithm": found.algorithm,
            "count": len(found.communities),
            "modularity": found.modularity,
            "parameters": found.parameters,
            "stability": found.stability,
            "notes": found.notes,
            "modules": found.modules,
            "membership": found.membership,
        }
    if results.coexpression is not None:
        coexpression = results.coexpression
        document["coexpression"] = {
            "summary": coexpression.summary(),
            "excluded_genes": coexpression.excluded,
            "notes": coexpression.notes,
            "associations": coexpression.significant,
        }
    if results.robustness is not None:
        document["robustness"] = {
            "parameters": results.robustness.parameters,
            "summary": results.robustness.summary,
            "curves": results.robustness.curves,
            "notes": results.robustness.notes,
        }
    if results.comparisons:
        document["comparisons"] = [
            {
                "first": item.first, "second": item.second, "summary": item.summary,
                "differences": item.differences, "notes": item.notes,
                "rank_changes": item.rank_changes,
            }
            for item in results.comparisons
        ]  # fmt: skip
    if results.enrichment is not None:
        enriched = results.enrichment
        document["enrichment"] = {
            "parameters": enriched.parameters,
            "annotation": enriched.annotation,
            "notes": enriched.notes,
            "significant_count": len(enriched.significant),
            "table": enriched.significant,
        }
    return document


def write_tables(results: AnalysisResults, directory: Path) -> list[Path]:
    """Write every result table as TSV, including the audit of all input records."""
    directory.mkdir(parents=True, exist_ok=True)
    network = results.network
    tables: dict[str, pd.DataFrame] = {
        "record_audit": record_audit(network),
        "issues": pd.DataFrame(
            [vars(issue) for issue in network.issues],
            columns=["severity", "code", "message", "line", "record_id", "raw"],
        ),
        "degree_distribution": degree_distribution(network),
    }
    if results.statistics is not None:
        tables["statistics"] = pd.DataFrame(
            {"statistic": list(results.statistics), "value": [str(v) for v in results.statistics.values()]}
        )
    optional: Mapping[str, pd.DataFrame | None] = {
        "degree": results.degrees,
        "centrality": results.centrality.table if results.centrality else None,
        "hub_ranking": results.hubs.table if results.hubs else None,
        "modules": results.communities.modules if results.communities else None,
        "module_membership": results.communities.membership_table() if results.communities else None,
        "coexpression": results.coexpression.significant if results.coexpression else None,
        "robustness_curves": results.robustness.curves if results.robustness else None,
        "robustness_summary": results.robustness.summary if results.robustness else None,
        "enrichment": results.enrichment.table if results.enrichment else None,
        "comparison": comparison_table(results.comparisons) if results.comparisons else None,
    }
    tables.update({name: table for name, table in optional.items() if table is not None})
    paths = []
    for name, table in tables.items():
        path = directory / f"{name}.tsv"
        write_table(table, path)
        paths.append(path)
    return [*paths, *write_comparison_tables(results.comparisons, directory)]


def write_comparison_tables(comparisons: Sequence[ComparisonResult], directory: Path) -> list[Path]:
    """Write node, edge and rank tables of every network pair."""
    paths = []
    for item in comparisons:
        stem = f"comparison_{item.first}_vs_{item.second}".replace("/", "_").replace(" ", "_")
        for kind, table in (("nodes", item.nodes), ("edges", item.edges), ("ranks", item.rank_changes)):
            path = directory / f"{stem}_{kind}.tsv"
            write_table(table, path)
            paths.append(path)
    return paths


def record_audit(network: BiologicalNetwork) -> pd.DataFrame:
    """Return every input record and malformed line with its disposition."""
    columns = [
        "record_id", "dataset", "line", "source_gene", "target_gene", "interaction_type",
        "confidence_score", "evidence_source", "evidence_class", "direction", "weight",
        "disposition",
    ]  # fmt: skip
    frame = network.records.reindex(columns=columns).copy()
    if network.malformed:
        extra = pd.DataFrame(
            [
                {"line": issue.line, "disposition": f"not usable: {issue.message}"}
                for issue in network.malformed
            ],
        ).reindex(columns=columns)
        frame = pd.DataFrame(
            [*frame.to_dict(orient="records"), *extra.to_dict(orient="records")], columns=columns
        )
    return frame
