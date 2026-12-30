"""Command line interface."""

from __future__ import annotations

import shlex
import sys
from collections.abc import Callable, Iterator, Sequence
from contextlib import contextmanager
from pathlib import Path
from typing import Annotated, Any

import pandas as pd
import typer

from genenetwork import __version__, pipeline, reporting, visualization
from genenetwork.centrality import centrality_analysis
from genenetwork.communities import detect_communities
from genenetwork.comparison import compare_networks, comparison_table, map_nodes, read_node_map
from genenetwork.config import Config, load_config
from genenetwork.enrichment import (
    EnrichmentResult,
    enrichment_analysis,
    read_annotations,
    read_enrichment_results,
)
from genenetwork.exporters import EXPORT_FORMATS, export_network
from genenetwork.hubs import identify_hubs
from genenetwork.metadata import attach_metadata, read_metadata
from genenetwork.network_builder import BiologicalNetwork, build_network, merge_tables
from genenetwork.parser import read_expression, read_gene_list, read_interactions
from genenetwork.robustness import robustness_analysis, simulate_removal
from genenetwork.utils import ConfigError, GeneNetworkError, dump_json, write_table

app = typer.Typer(
    name="genenetwork",
    help="Gene interaction network and systems biology analysis toolkit.",
    no_args_is_help=True,
    add_completion=False,
    pretty_exceptions_enable=False,
)

InputFiles = Annotated[
    list[Path], typer.Option("--input", "-i", help="Interaction or network file; repeat to merge.")
]
InputFile = Annotated[Path, typer.Option("--input", "-i", help="Input file.")]
Output = Annotated[Path, typer.Option("--output", "-o", help="Output directory.")]
ConfigFile = Annotated[Path | None, typer.Option("--config", help="YAML configuration file.")]
Seed = Annotated[int | None, typer.Option("--seed", help="Random seed.")]
Threads = Annotated[int | None, typer.Option("--threads", help="Worker processes.")]
InputFormat = Annotated[
    str,
    typer.Option(
        "--input-format",
        help="auto, csv, tsv, edgelist, sif, graphml, gml, json, string, biogrid or mitab.",
    ),
]
Column = Annotated[
    list[str] | None,
    typer.Option("--column", help="Column mapping such as source_gene=GeneA; repeatable."),
]
NetworkType = Annotated[str | None, typer.Option("--network-type", help="auto, undirected or directed.")]
Kind = Annotated[
    str | None,
    typer.Option("--kind", help="gene_interaction, ppi, regulatory, coexpression or custom."),
]
Confidence = Annotated[
    float | None, typer.Option("--confidence", help="Minimum confidence (0-1, after scaling).")
]
Scale = Annotated[
    float | None,
    typer.Option("--confidence-scale", help="Upper bound of input scores; 1000 for STRING."),
]
InteractionType = Annotated[
    list[str] | None, typer.Option("--interaction-type", help="Keep only this type; repeatable.")
]
EvidenceClass = Annotated[
    list[str] | None, typer.Option("--evidence-class", help="Keep only this class; repeatable.")
]
Metadata = Annotated[Path | None, typer.Option("--metadata", help="Gene metadata table.")]
Organism = Annotated[str | None, typer.Option("--organism", help="Organism name for the reports.")]
Condition = Annotated[str | None, typer.Option("--condition", help="Condition, tissue or treatment.")]
Formats = Annotated[
    str, typer.Option("--format", help="Reports: all, or a comma list of html, markdown, json.")
]
GenesAs = Annotated[
    str, typer.Option("--genes-as", help="Orientation of the expression matrix: rows or columns.")
]
Threshold = Annotated[float | None, typer.Option("--threshold", help="Minimum absolute correlation.")]
Annotations = Annotated[Path | None, typer.Option("--annotations", help="Gene sets as GMT or long table.")]
AnnotationVersion = Annotated[
    str | None, typer.Option("--annotation-version", help="Database version or retrieval date.")
]
Background = Annotated[
    Path | None,
    typer.Option("--background", help="Background genes, one per line. Default: network genes."),
]


def _say(message: str) -> None:
    typer.echo(message, err=True)


@contextmanager
def _errors() -> Iterator[None]:
    """Turn expected errors into a short message and exit code 1."""
    try:
        yield
    except GeneNetworkError as exc:
        typer.secho(f"Error: {exc}", fg=typer.colors.RED, err=True)
        raise typer.Exit(1) from exc
    except OSError as exc:
        typer.secho(f"File error: {exc}", fg=typer.colors.RED, err=True)
        raise typer.Exit(1) from exc


def _split(text: str) -> list[str]:
    return [part.strip() for part in text.split(",") if part.strip()]


def _config(path: Path | None, **options: Any) -> Config:
    """Load the configuration and apply command line options of the form section__key."""
    config = load_config(path)
    for name, value in options.items():
        if value is None or value == []:
            continue
        section, _, key = name.rpartition("__")
        setattr(getattr(config, section) if section else config, key, value)
    config.validate()
    return config


def _columns(items: Sequence[str] | None) -> dict[str, str]:
    mapping = {}
    for item in items or []:
        name, separator, original = item.partition("=")
        if not separator:
            raise ConfigError(f"--column needs the form name=column, got {item!r}.")
        mapping[name.strip()] = original.strip()
    return mapping


def _prepare_output(directory: Path, inputs: Sequence[Path | None]) -> None:
    """Create the output directory; refuse one that holds an input file."""
    target = directory.resolve()
    for path in inputs:
        if path is not None and target in path.resolve().parents:
            raise ConfigError(
                f"{path} lies inside the output directory. Choose another output directory so that "
                "input data cannot be overwritten."
            )
    directory.mkdir(parents=True, exist_ok=True)


def _load_network(
    inputs: Sequence[Path], config: Config, input_format: str = "auto",
    columns: Sequence[str] | None = None, metadata: Path | None = None,
    organism: str | None = None, condition: str | None = None, name: str | None = None,
) -> BiologicalNetwork:  # fmt: skip
    mapping = _columns(columns)
    tables = [read_interactions(path, input_format, mapping) for path in inputs]
    table = tables[0] if len(tables) == 1 else merge_tables(tables)
    network = build_network(table, config.network, name, organism, condition)
    if metadata is not None:
        attach_metadata(network, read_metadata(metadata))
    _say(
        f"{network.name}: {network.graph.number_of_nodes():,} genes, "
        f"{network.graph.number_of_edges():,} {'directed' if network.directed else 'undirected'} "
        f"{'weighted' if network.weighted else 'unweighted'} edges"
    )
    for outcome, count in network.disposition_counts().items():
        if outcome != "used":
            _say(f"  {count:,} records: {outcome.replace('_', ' ')}")
    warnings = sum(issue.severity != "info" for issue in network.issues)
    if warnings:
        _say(f"  {warnings:,} data warnings or errors, see issues.tsv")
    return network


def _command() -> str:
    return shlex.join(["genenetwork", *sys.argv[1:]])


def _show(frame: pd.DataFrame, rows: int = 10) -> None:
    typer.echo(frame.head(rows).to_string(index=False, float_format=lambda v: f"{v:.4g}"))


def _done(directory: Path) -> None:
    _say(f"Results written to {directory}")


def _version(value: bool) -> None:
    if value:
        typer.echo(f"GeneNetwork {__version__}")
        raise typer.Exit


@app.callback()
def callback(
    version: Annotated[
        bool, typer.Option("--version", callback=_version, is_eager=True, help="Show the version.")
    ] = False,
) -> None:
    """Build, analyse, compare and draw biological networks."""


@app.command()
def analyze(
    output: Output,
    inputs: Annotated[
        list[Path] | None,
        typer.Option("--input", "-i", help="Interaction or network file; repeat to merge."),
    ] = None,
    expression: Annotated[
        Path | None,
        typer.Option("--expression", help="Expression matrix. Without --input it is the network."),
    ] = None,
    genes_as: GenesAs = "rows",
    network_type: NetworkType = None,
    kind: Kind = None,
    confidence: Confidence = None,
    confidence_scale: Scale = None,
    interaction_type: InteractionType = None,
    evidence_class: EvidenceClass = None,
    threshold: Threshold = None,
    centrality: Annotated[
        str | None, typer.Option("--centrality", help="all, or a comma list of metrics.")
    ] = None,
    algorithm: Annotated[
        str | None, typer.Option("--algorithm", help="louvain, leiden, greedy or components.")
    ] = None,
    metadata: Metadata = None,
    annotations: Annotations = None,
    annotation_version: AnnotationVersion = None,
    background: Background = None,
    compare_with: Annotated[
        list[Path] | None,
        typer.Option("--compare-with", help="Network built with the same rules; repeatable."),
    ] = None,
    robustness: Annotated[
        bool, typer.Option("--robustness/--no-robustness", help="Run the removal simulations.")
    ] = True,
    figures: Annotated[bool, typer.Option("--figures/--no-figures", help="Draw figures.")] = True,
    report_format: Formats = "all",
    title: Annotated[str, typer.Option("--title", help="Report title.")] = "GeneNetwork analysis",
    organism: Organism = None,
    condition: Condition = None,
    input_format: InputFormat = "auto",
    column: Column = None,
    config: ConfigFile = None,
    seed: Seed = None,
    threads: Threads = None,
) -> None:
    """Run the complete analysis and write tables, figures and reports."""
    with _errors():
        formats = reporting.parse_formats(_split(report_format))
        settings = _config(
            config, seed=seed, threads=threads, network__network_type=network_type,
            network__kind=kind, network__confidence=confidence,
            network__confidence_scale=confidence_scale,
            network__interaction_types=interaction_type, network__evidence_classes=evidence_class,
            coexpression__threshold=threshold, communities__algorithm=algorithm,
            centrality__metrics=_split(centrality) if centrality else None,
        )  # fmt: skip
        if not inputs and expression is None:
            raise ConfigError("Give --input, --expression or both.")
        others = [expression, metadata, annotations, background, config, *(compare_with or [])]
        _prepare_output(output, [*(inputs or []), *others])
        coexpression = None
        if expression is not None:
            _say("Co-expression")
            coexpression, network = pipeline.run_coexpression(
                read_expression(expression, genes_as), settings,
                expression.name.split(".")[0], organism, condition,
            )  # fmt: skip
            _say(f"  {len(coexpression.significant):,} of {coexpression.pairs_tested:,} pairs kept")
        if inputs:
            network = _load_network(inputs, settings, input_format, column, metadata, organism, condition)
        elif metadata is not None:
            attach_metadata(network, read_metadata(metadata))
        results = pipeline.analyze_topology(network, settings, robustness, _say)
        results.title, results.command = title, _command()
        results.coexpression = coexpression
        if compare_with:
            _say("Comparison")
            networks = [network]
            networks += [
                _load_network([path], settings, input_format, column, organism=organism)
                for path in compare_with
            ]
            results.comparisons = compare_networks(
                networks, algorithm=settings.communities.algorithm, seed=settings.seed
            )
        if annotations is not None and results.communities is not None:
            _say("Enrichment")
            genes = read_gene_list(background) if background else list(network.graph)
            results.enrichment = pipeline.enrich_modules(
                results.communities,
                read_annotations(annotations, version=annotation_version, organism=organism),
                genes, settings,
                str(background) if background else "all genes in the network",
            )  # fmt: skip
        else:
            results.skipped["enrichment"] = "No annotation file was given."
        pipeline.write_tables(results, output / "tables")
        export_network(network, output / "network")
        if figures:
            pipeline.create_figures(results, output / "figures", _say)
        reporting.write_reports(pipeline.results_document(results), output, formats)
        _done(output)


@app.command()
def build(
    inputs: InputFiles,
    output: Output,
    network_type: NetworkType = None,
    kind: Kind = None,
    confidence: Confidence = None,
    confidence_scale: Scale = None,
    interaction_type: InteractionType = None,
    evidence_class: EvidenceClass = None,
    metadata: Metadata = None,
    export: Annotated[
        str, typer.Option("--format", help=f"all, or a comma list of {', '.join(EXPORT_FORMATS)}.")
    ] = "all",
    input_format: InputFormat = "auto",
    column: Column = None,
    config: ConfigFile = None,
) -> None:
    """Validate and merge interactions, then export the network."""
    with _errors():
        settings = _config(
            config, network__network_type=network_type, network__kind=kind,
            network__confidence=confidence, network__confidence_scale=confidence_scale,
            network__interaction_types=interaction_type, network__evidence_classes=evidence_class,
        )  # fmt: skip
        _prepare_output(output, [*inputs, metadata, config])
        network = _load_network(inputs, settings, input_format, column, metadata)
        formats = EXPORT_FORMATS if export == "all" else tuple(_split(export))
        export_network(network, output, network.name, formats)
        results = pipeline.AnalysisResults(network, settings)
        pipeline.write_tables(results, output / "tables")
        _done(output)


@app.command()
def centrality(
    inputs: InputFiles,
    output: Output,
    metrics: Annotated[
        str | None, typer.Option("--centrality", help="all, or a comma list of metrics.")
    ] = None,
    top: Annotated[int | None, typer.Option("--top", help="Number of hub candidates.")] = None,
    network_type: NetworkType = None,
    confidence: Confidence = None,
    confidence_scale: Scale = None,
    input_format: InputFormat = "auto",
    column: Column = None,
    config: ConfigFile = None,
    seed: Seed = None,
    threads: Threads = None,
) -> None:
    """Calculate centralities and rank hub candidates."""
    with _errors():
        settings = _config(
            config, seed=seed, threads=threads, network__network_type=network_type,
            network__confidence=confidence, network__confidence_scale=confidence_scale,
            centrality__metrics=_split(metrics) if metrics else None, hubs__top_n=top,
        )  # fmt: skip
        _prepare_output(output, [*inputs, config])
        network = _load_network(inputs, settings, input_format, column)
        names = dict.fromkeys([*settings.centrality.metrics, *settings.hubs.metrics, "degree"])
        result = centrality_analysis(
            network, names, settings.centrality.betweenness_samples, settings.centrality.damping,
            settings.seed, settings.threads,
        )  # fmt: skip
        fraction = settings.hubs.top_fraction
        hubs = identify_hubs(
            result, settings.hubs.metrics, None if fraction else settings.hubs.top_n, fraction,
            settings.hubs.min_degree,
        )  # fmt: skip
        write_table(result.table, output / "centrality.tsv")
        write_table(hubs.table, output / "hub_ranking.tsv")
        for note in [*result.notes, *hubs.notes]:
            _say(f"  Note: {note}")
        typer.echo("Hub candidates (computational, not proof of biological importance):")
        _show(hubs.candidates[["hub_rank", "gene", "hub_score", *hubs.metrics]])
        _done(output)


@app.command()
def communities(
    inputs: InputFiles,
    output: Output,
    algorithm: Annotated[
        str | None, typer.Option("--algorithm", help="louvain, leiden, greedy or components.")
    ] = None,
    resolution: Annotated[
        float | None, typer.Option("--resolution", help="Higher values give smaller modules.")
    ] = None,
    network_type: NetworkType = None,
    confidence: Confidence = None,
    confidence_scale: Scale = None,
    input_format: InputFormat = "auto",
    column: Column = None,
    config: ConfigFile = None,
    seed: Seed = None,
) -> None:
    """Detect network modules."""
    with _errors():
        settings = _config(
            config, seed=seed, network__network_type=network_type, network__confidence=confidence,
            network__confidence_scale=confidence_scale, communities__algorithm=algorithm,
            communities__resolution=resolution,
        )  # fmt: skip
        _prepare_output(output, [*inputs, config])
        network = _load_network(inputs, settings, input_format, column)
        options = settings.communities
        result = detect_communities(
            network, options.algorithm, options.resolution, settings.seed, options.runs
        )
        write_table(result.modules, output / "modules.tsv")
        write_table(result.membership_table(), output / "module_membership.tsv")
        for note in result.notes:
            _say(f"  Note: {note}")
        typer.echo(
            f"{len(result.communities)} modules, modularity "
            f"{reporting.format_value(result.modularity)} ({result.algorithm})"
        )
        if result.stability:
            typer.echo(
                f"Mean adjusted Rand index over {result.stability['runs']} runs: "
                f"{result.stability['mean_pairwise_ari']:.3f}"
            )
        _show(result.modules[["module", "size", "internal_edges", "external_edges"]])
        _done(output)


@app.command()
def coexpression(
    matrix: InputFile,
    output: Output,
    genes_as: GenesAs = "rows",
    method: Annotated[str | None, typer.Option("--method", help="pearson, spearman or partial.")] = None,
    threshold: Threshold = None,
    alpha: Annotated[float | None, typer.Option("--alpha", help="Maximum adjusted p-value.")] = None,
    correction: Annotated[
        str | None, typer.Option("--correction", help="bh, by, holm, bonferroni or none.")
    ] = None,
    top_variable: Annotated[
        int | None, typer.Option("--top-variable", help="Test only the most variable genes.")
    ] = None,
    config: ConfigFile = None,
) -> None:
    """Build a co-expression network from a normalised expression matrix."""
    with _errors():
        settings = _config(
            config, coexpression__method=method, coexpression__threshold=threshold,
            coexpression__alpha=alpha, coexpression__correction=correction,
            coexpression__top_variable=top_variable,
        )  # fmt: skip
        _prepare_output(output, [matrix, config])
        result, network = pipeline.run_coexpression(
            read_expression(matrix, genes_as), settings, matrix.name.split(".")[0]
        )
        write_table(result.significant, output / "coexpression.tsv")
        excluded = pd.DataFrame(list(result.excluded.items()), columns=["gene", "reason"])
        write_table(excluded, output / "excluded_genes.tsv")
        export_network(network, output / "network")
        for name, figure in (
            ("coexpression_heatmap", visualization.plot_coexpression_heatmap(result)),
            ("correlation_distribution", visualization.plot_correlation_distribution(result)),
        ):
            visualization.save_figure(
                figure, output / "figures", name, settings.output.figure_formats, settings.output.dpi
            )
        for note in result.notes:
            _say(f"  Note: {note}")
        for key, value in result.summary().items():
            typer.echo(f"{key.replace('_', ' ')}: {reporting.format_value(value)}")
        typer.echo("Correlation is not evidence of direct interaction or causality.")
        _done(output)


@app.command()
def robustness(
    inputs: InputFiles,
    output: Output,
    strategy: Annotated[
        list[str] | None,
        typer.Option("--strategy", help="random_nodes, degree, betweenness, random_edges."),
    ] = None,
    replicates: Annotated[int | None, typer.Option("--replicates", help="Random replicates.")] = None,
    steps: Annotated[int | None, typer.Option("--steps", help="Steps of the removal grid.")] = None,
    remove: Annotated[
        str | None, typer.Option("--remove", help="Also remove this comma list of genes at once.")
    ] = None,
    network_type: NetworkType = None,
    confidence: Confidence = None,
    confidence_scale: Scale = None,
    input_format: InputFormat = "auto",
    column: Column = None,
    config: ConfigFile = None,
    seed: Seed = None,
    threads: Threads = None,
) -> None:
    """Simulate node and edge removal (computational perturbation)."""
    with _errors():
        settings = _config(
            config, seed=seed, threads=threads, network__network_type=network_type,
            network__confidence=confidence, network__confidence_scale=confidence_scale,
            robustness__strategies=strategy, robustness__replicates=replicates,
            robustness__steps=steps,
        )  # fmt: skip
        _prepare_output(output, [*inputs, config])
        network = _load_network(inputs, settings, input_format, column)
        result = robustness_analysis(network, settings.robustness, settings.seed, settings.threads)
        write_table(result.curves, output / "robustness_curves.tsv")
        write_table(result.summary, output / "robustness_summary.tsv")
        visualization.save_figure(
            visualization.plot_robustness(result), output, "robustness",
            settings.output.figure_formats, settings.output.dpi,
        )  # fmt: skip
        typer.echo("Computational perturbation simulation, not a knockout prediction:")
        _show(result.summary)
        if remove:
            effect = simulate_removal(network, _split(remove))
            dump_json(effect, output / "gene_removal.json")
            typer.echo(
                f"Removing {', '.join(effect['removed_genes'])}: largest component "
                f"{effect['before']['lcc_size']:.0f} to {effect['after']['lcc_size']:.0f} genes, "
                f"components {effect['before']['components']:.0f} to "
                f"{effect['after']['components']:.0f}"
            )
        _done(output)


@app.command()
def compare(
    inputs: Annotated[list[Path], typer.Option("--input", "-i", help="Network file; give two or more.")],
    output: Output,
    label: Annotated[list[str] | None, typer.Option("--label", help="Network name, in input order.")] = None,
    organism: Annotated[
        list[str] | None, typer.Option("--organism", help="Organism, in input order.")
    ] = None,
    condition: Annotated[
        list[str] | None, typer.Option("--condition", help="Condition, in input order.")
    ] = None,
    node_map: Annotated[
        Path | None,
        typer.Option("--node-map", help="One-to-one ortholog table: first to second network."),
    ] = None,
    allow_incompatible: Annotated[
        bool, typer.Option("--allow-incompatible", help="Compare differently defined networks.")
    ] = False,
    network_type: NetworkType = None,
    kind: Kind = None,
    confidence: Confidence = None,
    confidence_scale: Scale = None,
    input_format: InputFormat = "auto",
    column: Column = None,
    config: ConfigFile = None,
    seed: Seed = None,
) -> None:
    """Compare two or more networks."""
    with _errors():
        settings = _config(
            config, seed=seed, network__network_type=network_type, network__kind=kind,
            network__confidence=confidence, network__confidence_scale=confidence_scale,
        )  # fmt: skip
        if len(inputs) < 2:
            raise ConfigError("Give at least two --input files.")
        for name, values in (("label", label), ("organism", organism), ("condition", condition)):
            if values and len(values) != len(inputs):
                raise ConfigError(f"Give --{name} once for every --input, or not at all.")
        if node_map is not None and len(inputs) != 2:
            raise ConfigError("--node-map works with exactly two networks.")
        _prepare_output(output, [*inputs, node_map, config])
        networks = [
            _load_network(
                [path], settings, input_format, column,
                organism=organism[i] if organism else None,
                condition=condition[i] if condition else None,
                name=label[i] if label else None,
            )
            for i, path in enumerate(inputs)
        ]  # fmt: skip
        if node_map is not None:
            networks[0] = map_nodes(networks[0], read_node_map(node_map))
        results = compare_networks(
            networks, allow_incompatible=allow_incompatible, mapped=node_map is not None,
            algorithm=settings.communities.algorithm, seed=settings.seed,
        )  # fmt: skip
        table = comparison_table(results)
        write_table(table, output / "comparison.tsv")
        pipeline.write_comparison_tables(results, output)
        dump_json(
            [
                {"first": r.first, "second": r.second, "summary": r.summary,
                 "differences": r.differences, "notes": r.notes}
                for r in results
            ],
            output / "comparison.json",
        )  # fmt: skip
        visualization.save_figure(
            visualization.plot_comparison(results), output, "comparison",
            settings.output.figure_formats, settings.output.dpi,
        )  # fmt: skip
        for item in results:
            for text in item.differences:
                _say(f"  Difference in definition: {text}")
        _show(table[["first", "second", "shared_nodes", "node_jaccard", "shared_edges", "edge_jaccard"]])
        _done(output)


def _gene_queries(genes: Path | None, membership: Path | None, minimum: int) -> dict[str, list[str]]:
    if (genes is None) == (membership is None):
        raise ConfigError("Give either --genes or --modules.")
    if genes is not None:
        return {"genes": read_gene_list(genes)}
    assert membership is not None
    frame = pd.read_csv(membership, sep="\t", dtype=str, keep_default_na=False)
    if not {"gene", "module"} <= set(frame.columns):
        raise ConfigError("The module table needs the columns gene and module.")
    groups = {f"M{name}": list(part["gene"]) for name, part in frame.groupby("module", sort=False)}
    return {name: members for name, members in groups.items() if len(members) >= minimum}


@app.command()
def enrich(
    output: Output,
    genes: Annotated[Path | None, typer.Option("--genes", help="Gene list, one identifier per line.")] = None,
    modules: Annotated[
        Path | None, typer.Option("--modules", help="module_membership.tsv of an analysis.")
    ] = None,
    annotations: Annotations = None,
    annotation_version: AnnotationVersion = None,
    background: Annotated[
        Path | None, typer.Option("--background", help="Background genes, one per line.")
    ] = None,
    results_file: Annotated[
        Path | None,
        typer.Option("--results", help="Import a g:Profiler or Enrichr export instead."),
    ] = None,
    online: Annotated[
        bool, typer.Option("--gprofiler", help="Send the genes to the g:Profiler web service.")
    ] = False,
    organism: Annotated[
        str | None, typer.Option("--organism", help="Organism; for g:Profiler its id, e.g. hsapiens.")
    ] = None,
    sources: Annotated[
        str, typer.Option("--sources", help="g:Profiler data sources.")
    ] = "GO:BP,GO:MF,GO:CC,REAC",
    config: ConfigFile = None,
) -> None:
    """Test gene lists or modules for over-represented annotations."""
    with _errors():
        settings = _config(config)
        options = settings.enrichment
        if sum([annotations is not None, results_file is not None, online]) != 1:
            raise ConfigError("Choose one of --annotations, --results and --gprofiler.")
        _prepare_output(output, [genes, modules, annotations, background, results_file, config])
        universe = read_gene_list(background) if background else None
        result: EnrichmentResult
        if results_file is not None:
            result = read_enrichment_results(results_file)
        else:
            queries = _gene_queries(genes, modules, options.min_module_size)
            if online:
                from genenetwork.integrations import gprofiler_enrichment

                if not organism:
                    raise ConfigError("--gprofiler needs --organism, for example hsapiens.")
                _say("Sending gene identifiers to g:Profiler")
                result = gprofiler_enrichment(queries, organism, universe, _split(sources), options.alpha)
            else:
                assert annotations is not None
                if universe is None:
                    raise ConfigError(
                        "Local enrichment needs --background: the genes that could have been "
                        "selected, for example all genes in the network."
                    )
                result = enrichment_analysis(
                    queries,
                    read_annotations(annotations, version=annotation_version, organism=organism),
                    universe, options.correction, options.alpha, options.min_term_size,
                    options.max_term_size, options.scope, str(background),
                )  # fmt: skip
        write_table(result.table, output / "enrichment.tsv")
        dump_json(
            {"parameters": result.parameters, "annotation": result.annotation, "notes": result.notes},
            output / "enrichment_metadata.json",
        )
        for note in result.notes:
            _say(f"  Note: {note}")
        found = result.significant
        typer.echo(f"{len(found)} significant terms")
        if len(found):
            _show(found[["query", "term_id", "term_name", "overlap", "p_adjusted"]])
            visualization.save_figure(
                visualization.plot_enrichment(result), output, "enrichment",
                settings.output.figure_formats, settings.output.dpi,
            )  # fmt: skip
        _done(output)


@app.command()
def visualize(
    inputs: InputFiles,
    output: Output,
    network_type: NetworkType = None,
    confidence: Confidence = None,
    confidence_scale: Scale = None,
    metadata: Metadata = None,
    input_format: InputFormat = "auto",
    column: Column = None,
    config: ConfigFile = None,
    seed: Seed = None,
    threads: Threads = None,
) -> None:
    """Draw the network figures without writing reports."""
    with _errors():
        settings = _config(
            config, seed=seed, threads=threads, network__network_type=network_type,
            network__confidence=confidence, network__confidence_scale=confidence_scale,
        )  # fmt: skip
        _prepare_output(output, [*inputs, metadata, config])
        network = _load_network(inputs, settings, input_format, column, metadata)
        results = pipeline.analyze_topology(network, settings, robustness=False)
        pipeline.create_figures(results, output, _say)
        for name, reason in results.skipped.items():
            if name.startswith("figure:"):
                _say(f"  Not drawn, {name.removeprefix('figure:')}: {reason}")
        _done(output)


@app.command()
def report(
    results_file: Annotated[Path, typer.Option("--input", "-i", help="results.json of an earlier analysis.")],
    output: Output,
    report_format: Annotated[
        str, typer.Option("--format", help="Comma list of html and markdown.")
    ] = "html,markdown",
) -> None:
    """Render reports again from results.json, without repeating the analysis."""
    with _errors():
        document = reporting.load_document(results_file)
        paths = reporting.write_reports(
            document, output, _split(report_format), results_file.resolve().parent
        )
        for path in paths:
            typer.echo(str(path))


@app.command("fetch-string")
def fetch_string(
    genes: Annotated[Path, typer.Option("--genes", help="Gene list, one identifier per line.")],
    species: Annotated[int, typer.Option("--species", help="NCBI taxonomy id, e.g. 9606.")],
    output: Annotated[Path, typer.Option("--output", "-o", help="TSV file to create.")],
    score: Annotated[int, typer.Option("--score", help="Minimum combined score, 0-1000.")] = 400,
    network: Annotated[str, typer.Option("--string-network", help="functional or physical.")] = "functional",
) -> None:
    """Download a STRING network for later offline analysis (needs internet)."""
    from genenetwork.integrations import fetch_string_network

    with _errors():
        if output.exists():
            raise ConfigError(f"{output} exists already; it was not overwritten.")
        output.parent.mkdir(parents=True, exist_ok=True)
        _say("Sending gene identifiers to STRING")
        info = fetch_string_network(read_gene_list(genes), species, output, score, network)
        dump_json(info, output.with_suffix(".provenance.json"))
        typer.echo(f"STRING {info['version']} saved to {output}")
        typer.echo(
            f"Analyse it with: genenetwork analyze --input {output} --input-format string --output DIR"
        )


def main() -> None:
    """Entry point of the ``genenetwork`` command."""
    run: Callable[[], None] = app
    run()
