"""Build biological networks from validated interaction records.

Rules applied, in this order:

1. Records that failed validation are excluded and keep their validation status.
2. Interaction type, evidence class and confidence filters act on single records.
3. Records are grouped by gene pair (ordered pair in directed networks).
4. Within a pair, one evidence class is primary. Scores are aggregated inside that class
   only, unless the user explicitly asks to combine classes.
5. Every record receives a disposition, so the audit accounts for all of them.
"""

from __future__ import annotations

import math
from collections import Counter
from collections.abc import Iterable, Sequence
from dataclasses import asdict, dataclass, field
from typing import Any

import networkx as nx
import numpy as np
import pandas as pd

from genenetwork.parser import InteractionTable, Issue, is_missing
from genenetwork.utils import ConfigError, IncompatibleNetworksError
from genenetwork.validation import (
    EVIDENCE_CLASSES,
    ValidatedInteractions,
    clean_identifier,
    validate_interactions,
)

NETWORK_KINDS = ("gene_interaction", "ppi", "regulatory", "coexpression", "custom")
NETWORK_TYPES = ("auto", "undirected", "directed")
AGGREGATIONS = ("max", "mean", "min", "first", "noisy_or")
EVIDENCE_POLICIES = ("priority", "combine", "error")
DISTANCE_TRANSFORMS = ("inverse", "one_minus", "neg_log")
WEIGHT_SOURCES = ("auto", "weight", "confidence", "none")

_RESERVED = {
    "weight", "distance", "confidence_score", "sign", "interaction_type", "evidence_source",
    "evidence_class", "evidence_classes", "n_records", "record_ids", "datasets", "mixed_evidence",
    "sign_conflict", "direction_assumed", "source", "target", "key", "id",
}  # fmt: skip


@dataclass
class BuildConfig:
    """Rules used to turn records into a network."""

    network_type: str = "auto"
    kind: str = "gene_interaction"
    confidence: float = 0.0
    confidence_scale: float = 1.0
    missing_confidence: str = "exclude"
    interaction_types: list[str] = field(default_factory=list)
    evidence_classes: list[str] = field(default_factory=list)
    identifier_case: str = "preserve"
    aggregation: str = "max"
    evidence_policy: str = "priority"
    weight_source: str = "auto"
    distance_transform: str = "inverse"
    self_loops: str = "keep"
    isolated_nodes: str = "keep"
    undirected_records: str = "reciprocal"

    def validate(self) -> None:
        """Raise :class:`ConfigError` for values outside the documented choices."""
        choices: dict[str, Sequence[str]] = {
            "network_type": NETWORK_TYPES,
            "kind": NETWORK_KINDS,
            "missing_confidence": ("exclude", "keep"),
            "identifier_case": ("preserve", "upper"),
            "aggregation": AGGREGATIONS,
            "evidence_policy": EVIDENCE_POLICIES,
            "weight_source": WEIGHT_SOURCES,
            "distance_transform": DISTANCE_TRANSFORMS,
            "self_loops": ("keep", "remove"),
            "isolated_nodes": ("keep", "remove"),
            "undirected_records": ("reciprocal", "exclude", "error"),
        }
        for name, allowed in choices.items():
            if getattr(self, name) not in allowed:
                raise ConfigError(f"{name} must be one of {', '.join(allowed)}; got {getattr(self, name)!r}.")
        if not 0 <= self.confidence <= 1:
            raise ConfigError("confidence must be between 0 and 1 (after scaling).")
        if not self.confidence_scale > 0:
            raise ConfigError("confidence_scale must be positive.")
        unknown = set(self.evidence_classes) - set(EVIDENCE_CLASSES)
        if unknown:
            raise ConfigError(f"Unknown evidence classes: {', '.join(sorted(unknown))}.")
        if self.kind == "regulatory" and self.network_type == "undirected":
            raise ConfigError("A regulatory network needs direction; use network_type 'directed'.")
        if self.kind == "coexpression" and self.network_type == "directed":
            raise ConfigError("Co-expression is symmetric; a directed network is not defined.")


@dataclass
class BiologicalNetwork:
    """A NetworkX graph with its provenance and record audit."""

    graph: nx.Graph
    name: str
    kind: str = "gene_interaction"
    weighted: bool = False
    distance_transform: str = "inverse"
    organism: str | None = None
    condition: str | None = None
    records: pd.DataFrame = field(default_factory=pd.DataFrame)
    issues: list[Issue] = field(default_factory=list)
    malformed: list[Issue] = field(default_factory=list)
    inputs: list[dict[str, Any]] = field(default_factory=list)
    parameters: dict[str, Any] = field(default_factory=dict)

    @property
    def directed(self) -> bool:
        """Whether edges have a direction."""
        return bool(self.graph.is_directed())

    @property
    def weight_key(self) -> str | None:
        """Edge attribute holding tie strength, or None for unweighted networks."""
        return "weight" if self.weighted else None

    @property
    def distance_key(self) -> str | None:
        """Edge attribute holding path length, or None for unweighted networks."""
        return "distance" if self.weighted else None

    @property
    def self_loops(self) -> int:
        """Number of self-interactions kept in the graph."""
        return int(nx.number_of_selfloops(self.graph))

    def topology(self) -> nx.Graph:
        """Return a copy without self-loops, as used by all topology metrics.

        A self-interaction (homodimer, autoregulation) is biologically meaningful and stays
        in :attr:`graph`, but it connects nothing and would distort degree and clustering.
        """
        graph = self.graph.copy()
        graph.remove_edges_from(list(nx.selfloop_edges(graph)))
        return graph

    def undirected_topology(self) -> nx.Graph:
        """Return the loop-free undirected projection.

        Reciprocal edges become one edge that keeps the stronger weight.
        """
        return undirected_projection(self.topology())

    def disposition_counts(self) -> dict[str, int]:
        """Count records by what happened to them, malformed lines included."""
        counts = Counter(self.records["disposition"]) if "disposition" in self.records else Counter()
        if self.malformed:
            counts["not usable"] = len(self.malformed)
        return dict(sorted(counts.items()))

    def node_table(self) -> pd.DataFrame:
        """Return nodes with all metadata."""
        rows = [{"gene": node, **data} for node, data in self.graph.nodes(data=True)]
        return pd.DataFrame(rows) if rows else pd.DataFrame({"gene": []})

    def edge_table(self) -> pd.DataFrame:
        """Return edges with all metadata."""
        rows = [{"source_gene": u, "target_gene": v, **data} for u, v, data in self.graph.edges(data=True)]
        return pd.DataFrame(rows) if rows else pd.DataFrame({"source_gene": [], "target_gene": []})

    def to_multigraph(self) -> nx.MultiGraph:
        """Return one parallel edge per used record, to inspect separate evidence lines."""
        multi: nx.MultiGraph = nx.MultiDiGraph() if self.directed else nx.MultiGraph()
        multi.add_nodes_from(self.graph.nodes(data=True))
        if "disposition" not in self.records:
            return multi
        used = self.records[self.records["disposition"].isin(["used", "used_secondary"])]
        skip = {"source_gene", "target_gene", "status", "disposition", "edge_source", "edge_target"}
        for row in used.to_dict(orient="records"):
            attributes = {str(k): v for k, v in row.items() if k not in skip and not is_missing(v)}
            multi.add_edges_from([(row["edge_source"], row["edge_target"], attributes)])
            if self.directed and row.get("direction") == "undirected":
                multi.add_edges_from([(row["edge_target"], row["edge_source"], attributes)])
        return multi


def undirected_projection(graph: nx.Graph) -> nx.Graph:
    """Collapse a directed graph to an undirected one, keeping the stronger edge."""
    if not graph.is_directed():
        return graph
    result: nx.Graph = nx.Graph()
    result.add_nodes_from(graph.nodes(data=True))
    for source, target, data in graph.edges(data=True):
        if result.has_edge(source, target):
            if data.get("weight", 1.0) <= result[source][target].get("weight", 1.0):
                continue
            result.remove_edge(source, target)
        result.add_edges_from([(source, target, dict(data))])
    return result


def strength_to_distance(strength: float, transform: str) -> float:
    """Convert tie strength to path length: stronger ties are shorter."""
    if transform == "inverse":
        return 1.0 / strength
    if not 0 < strength <= 1:
        raise ConfigError(
            f"The {transform!r} distance needs weights in (0, 1]; found {strength:g}. Use 'inverse'."
        )
    # A tiny positive floor keeps strength 1 from becoming a zero-length edge.
    return max(1.0 - strength if transform == "one_minus" else -math.log(strength), 1e-9)


def aggregate(values: Sequence[float], method: str) -> float:
    """Combine scores of records that support the same edge."""
    if method == "max":
        return max(values)
    if method == "min":
        return min(values)
    if method == "mean":
        return float(np.mean(values))
    if method == "first":
        return values[0]
    if method == "noisy_or":
        if any(not 0 <= value <= 1 for value in values):
            raise ConfigError("noisy_or needs scores between 0 and 1.")
        return float(1.0 - np.prod([1.0 - value for value in values]))
    raise ConfigError(f"Unknown aggregation {method!r}.")


def _join(values: Iterable[Any]) -> str:
    """Join unique non-missing values in first-seen order."""
    return ";".join(dict.fromkeys(str(value) for value in values if not is_missing(value)))


def _summarise(values: Iterable[Any]) -> Any:
    """Return the single distinct value with its type, or all of them as joined text."""
    present = list(dict.fromkeys(value for value in values if not is_missing(value)))
    if len(present) == 1:
        value = present[0]
        return value.item() if isinstance(value, np.generic) else _scalar(value)
    return _join(present)


def _resolve_direction(frame: pd.DataFrame, config: BuildConfig) -> bool:
    if config.network_type != "auto":
        return config.network_type == "directed"
    if config.kind == "regulatory":
        return True
    if config.kind == "coexpression" or not len(frame):
        return False
    known = frame["direction"].map(lambda value: value in ("forward", "reverse"))
    return bool(known.all())


def _filter_records(frame: pd.DataFrame, config: BuildConfig) -> pd.Series:
    """Return the disposition of each record before edges are built."""
    wanted = {name.strip().lower() for name in config.interaction_types}
    out: list[str] = []
    for status, kind, evidence, confidence, source, target in zip(
        frame["status"], frame["interaction_type"], frame["evidence_class"],
        frame["confidence_score"], frame["source_gene"], frame["target_gene"], strict=True,
    ):  # fmt: skip
        if status != "valid":
            out.append(status)
        elif wanted and (is_missing(kind) or str(kind).strip().lower() not in wanted):
            out.append("filtered_interaction_type")
        elif config.evidence_classes and evidence not in config.evidence_classes:
            out.append("filtered_evidence_class")
        elif config.confidence > 0 and pd.isna(confidence):
            keep = config.missing_confidence == "keep"
            out.append("used" if keep else "filtered_missing_confidence")
        elif config.confidence > 0 and confidence < config.confidence:
            out.append("filtered_low_confidence")
        elif source == target and config.self_loops == "remove":
            out.append("removed_self_loop")
        else:
            out.append("used")
    return pd.Series(out, index=frame.index, dtype=object)


def _choose_weight(used: pd.DataFrame, config: BuildConfig, issues: list[Issue]) -> str | None:
    """Pick one weight column for the whole network. Scales are never mixed."""
    if config.weight_source == "none" or not len(used):
        return None
    columns = {"weight": "weight", "confidence": "confidence_score"}
    if config.weight_source != "auto":
        column = columns[config.weight_source]
        missing = int(used[column].isna().sum())
        if missing:
            raise ConfigError(
                f"weight_source '{config.weight_source}' needs a value in every used record; "
                f"{missing} of {len(used)} have none."
            )
        return column
    partial: list[str] = []
    for column in columns.values():
        available = int(used[column].notna().sum())
        if available == len(used):
            return column
        if available:
            partial.append(column)
    if partial:
        issues.append(
            Issue(
                "warning",
                "unweighted_network",
                f"{' and '.join(partial)} is incomplete, so the network was built unweighted. "
                "Filter the records or choose a weight source explicitly.",
            )
        )
    return None


def _edge_attributes(
    group: pd.DataFrame,
    weight_column: str | None,
    extra: list[str],
    config: BuildConfig,
    pair: tuple[str, str],
) -> tuple[dict[str, Any], set[int]]:
    """Summarise all records of one edge. Also return ids outside the primary class."""
    classes = sorted(set(group["evidence_class"]), key=EVIDENCE_CLASSES.index)
    mixed = "correlation" in classes and len(classes) > 1
    if len(classes) > 1 and config.evidence_policy == "error":
        raise IncompatibleNetworksError(
            f"{pair[0]} - {pair[1]} is supported by different evidence classes "
            f"({', '.join(classes)}) and evidence_policy is 'error'."
        )
    primary = group
    if config.evidence_policy == "priority":
        primary = group[group["evidence_class"] == classes[0]]
    secondary = set(group["record_id"]) - set(primary["record_id"])
    signs = {int(sign) for sign in primary["sign"] if sign}
    attributes: dict[str, Any] = {
        "interaction_type": _join(group["interaction_type"]),
        "evidence_source": _join(group["evidence_source"]),
        "evidence_class": classes[0],
        "evidence_classes": ";".join(classes),
        "mixed_evidence": mixed,
        "sign": signs.pop() if len(signs) == 1 else 0,
        "sign_conflict": len({int(s) for s in primary["sign"] if s}) > 1,
        "n_records": len(group),
        "record_ids": _join(group["record_id"]),
        "datasets": _join(group["dataset"]),
    }
    scores = [float(value) for value in primary["confidence_score"] if not pd.isna(value)]
    if scores:
        attributes["confidence_score"] = aggregate(scores, config.aggregation)
    if weight_column:
        method = config.aggregation
        if weight_column == "weight" and method == "noisy_or":
            method = "max"
        strengths = [abs(float(value)) for value in primary[weight_column]]
        attributes["weight"] = aggregate(strengths, method)
    for column in extra:
        summary = _summarise(group[column])
        if summary != "":
            attributes[f"input_{column}" if column in _RESERVED else column] = summary
    return attributes, secondary


def build_network(
    source: InteractionTable | ValidatedInteractions,
    config: BuildConfig | None = None,
    name: str | None = None,
    organism: str | None = None,
    condition: str | None = None,
) -> BiologicalNetwork:
    """Build a network and account for every input record."""
    config = config or BuildConfig()
    config.validate()
    inputs: list[dict[str, Any]] = []
    declared: dict[str, dict[str, Any]] = {}
    if isinstance(source, InteractionTable):
        validated = validate_interactions(source, config.confidence_scale, config.identifier_case)
        name = name or source.name
        inputs.append(
            {
                "name": source.name,
                "path": source.path,
                "sha256": source.sha256,
                "format": source.input_format,
                "records": len(source.records),
            }
        )
        for node, data in source.nodes.items():
            label = clean_identifier(node, config.identifier_case)
            if label is not None:
                declared[label] = data
    else:
        validated = source
    issues = list(validated.issues)
    frame = validated.records.copy()
    frame["disposition"] = _filter_records(frame, config)
    valid = frame[frame["status"] == "valid"]
    directed = _resolve_direction(valid, config)
    if config.kind == "ppi" and directed:
        issues.append(
            Issue("warning", "directed_ppi", "Physical binding is symmetric; direction kept as given.")
        )

    used = frame["disposition"] == "used"
    symmetric = used & ~frame["direction"].isin(["forward", "reverse"])
    if directed and symmetric.any():
        count = int(symmetric.sum())
        if config.undirected_records == "error":
            raise IncompatibleNetworksError(
                f"{count} records have no direction but a directed network was requested."
            )
        marked = int((symmetric & (frame["direction"] == "undirected")).sum())
        if config.undirected_records == "exclude":
            frame.loc[symmetric, "disposition"] = "excluded_undirected"
            action = "They were excluded."
        else:
            action = (
                f"{marked} marked undirected were added in both directions; {count - marked} "
                "without a direction value were read as source to target (direction_assumed)."
            )
        issues.append(
            Issue(
                "warning",
                "undirected_in_directed",
                f"{count} records carry no direction. {action}",
            )
        )
    if not directed and (frame.loc[used, "direction"].isin(["forward", "reverse"])).any():
        count = int(frame.loc[used, "direction"].isin(["forward", "reverse"]).sum())
        issues.append(
            Issue(
                "warning",
                "direction_ignored",
                f"{count} directed records were placed in an undirected network.",
            )
        )

    weight_column = _choose_weight(frame[frame["disposition"] == "used"], config, issues)
    if weight_column:
        zero = (frame["disposition"] == "used") & (frame[weight_column] == 0)
        if zero.any():
            frame.loc[zero, "disposition"] = "zero_weight"
            issues.append(
                Issue("warning", "zero_weight", f"{int(zero.sum())} records with weight 0 add no edge.")
            )

    # Orient each record, then group by pair.
    reverse = directed & (frame["direction"] == "reverse")
    edge_source = frame["source_gene"].where(~reverse, frame["target_gene"])
    edge_target = frame["target_gene"].where(~reverse, frame["source_gene"])
    if not directed:
        swap = pd.Series(
            [
                a is not None and b is not None and a > b
                for a, b in zip(edge_source, edge_target, strict=True)
            ],
            index=frame.index,
            dtype=bool,
        )
        edge_source, edge_target = (
            edge_source.where(~swap, edge_target),
            edge_target.where(~swap, edge_source),
        )
    frame["edge_source"], frame["edge_target"] = edge_source, edge_target

    canonical = {
        "record_id", "dataset", "line", "source_gene", "target_gene", "interaction_type",
        "confidence_score", "evidence_source", "evidence_class", "direction", "weight", "sign",
        "status", "disposition", "edge_source", "edge_target",
    }  # fmt: skip
    extra = [column for column in frame.columns if column not in canonical]
    working = frame[frame["disposition"] == "used"]
    if directed and config.undirected_records == "reciprocal":
        both = working[(working["direction"] == "undirected")].copy()
        both = both[both["edge_source"] != both["edge_target"]]
        both["edge_source"], both["edge_target"] = both["edge_target"], both["edge_source"]
        working = pd.concat([working, both])

    graph: nx.Graph = nx.DiGraph() if directed else nx.Graph()
    genes = set(declared)
    for column in ("source_gene", "target_gene"):
        genes.update(frame.loc[frame["status"] == "valid", column])
    for gene in sorted(genes):
        attributes = {_node_key(k): _scalar(v) for k, v in declared.get(gene, {}).items()}
        graph.add_node(gene, **attributes)

    secondary: set[int] = set()
    for pair, group in working.groupby(["edge_source", "edge_target"], sort=True):
        key = (str(pair[0]), str(pair[1]))
        attributes, outside = _edge_attributes(group, weight_column, extra, config, key)
        if directed:
            attributes["direction_assumed"] = not (group["direction"].isin(["forward", "reverse"]).any())
        if weight_column:
            attributes["distance"] = strength_to_distance(attributes["weight"], config.distance_transform)
        secondary |= outside
        if attributes["mixed_evidence"]:
            issues.append(
                Issue(
                    "warning",
                    "mixed_evidence",
                    f"{key[0]} - {key[1]} has both correlation and other evidence; "
                    + (
                        f"scored from {attributes['evidence_class']} records only."
                        if config.evidence_policy == "priority"
                        else "scores were combined on request."
                    ),
                )
            )
        if attributes["sign_conflict"]:
            issues.append(
                Issue(
                    "warning",
                    "sign_conflict",
                    f"{key[0]} - {key[1]} has activating and repressing records; sign set to 0.",
                )
            )
        graph.add_edges_from([(key[0], key[1], attributes)])
    frame.loc[frame["record_id"].isin(secondary), "disposition"] = "used_secondary"

    if config.isolated_nodes == "remove":
        isolated = sorted(nx.isolates(graph))
        graph.remove_nodes_from(isolated)
        if isolated:
            issues.append(
                Issue(
                    "info",
                    "isolated_removed",
                    f"{len(isolated)} isolated nodes were removed: {', '.join(isolated[:20])}"
                    f"{' ...' if len(isolated) > 20 else ''}.",
                )
            )
    return BiologicalNetwork(
        graph=graph,
        name=name or "network",
        kind=config.kind,
        weighted=weight_column is not None,
        distance_transform=config.distance_transform,
        organism=organism,
        condition=condition,
        records=frame,
        issues=issues,
        malformed=list(validated.malformed),
        inputs=inputs,
        parameters={
            **asdict(config),
            "resolved_network_type": "directed" if directed else "undirected",
            "weight_column": weight_column,
        },
    )


def _node_key(key: str) -> str:
    return f"input_{key}" if key in {"gene", "id"} else str(key)


def _scalar(value: Any) -> Any:
    """Keep plain values; turn nested structures into text so exports stay valid."""
    return value if isinstance(value, (str, int, float, bool)) else str(value)


def merge_tables(tables: Sequence[InteractionTable], name: str = "merged") -> InteractionTable:
    """Concatenate record tables so that the normal duplicate rules resolve overlaps.

    Merging happens on records, not on finished networks. Evidence classes, scores and
    provenance therefore pass through exactly the same rules as a single input.
    """
    if not tables:
        raise ConfigError("At least one table is required.")
    names = [table.name for table in tables]
    if len(set(names)) != len(names):
        raise ConfigError(f"Dataset names must be unique: {', '.join(names)}.")
    frame = pd.concat([table.records for table in tables], ignore_index=True)
    frame["record_id"] = range(1, len(frame) + 1)
    frame = frame.astype(object).where(frame.notna(), None)
    nodes: dict[str, dict[str, Any]] = {}
    for table in tables:
        for node, data in table.nodes.items():
            nodes.setdefault(node, {}).update({k: v for k, v in data.items() if k not in nodes.get(node, {})})
    return InteractionTable(
        records=frame,
        name=name,
        path=";".join(table.path or "" for table in tables),
        sha256=";".join(table.sha256 or "" for table in tables),
        input_format="merged",
        nodes=nodes,
        malformed=[issue for table in tables for issue in table.malformed],
        notes=[issue for table in tables for issue in table.notes],
    )
