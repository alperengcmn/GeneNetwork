"""Readers for interaction tables, network files and expression matrices.

Parsers keep every value as text. Type conversion and quality checks belong to
:mod:`genenetwork.validation`, so that a bad value is reported rather than coerced.
"""

from __future__ import annotations

import csv
import gzip
import io
import json
import re
from collections.abc import Iterator, Mapping
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import networkx as nx
import numpy as np
import pandas as pd

from genenetwork.utils import InputError, sha256_file

CANONICAL_COLUMNS = (
    "source_gene",
    "target_gene",
    "interaction_type",
    "confidence_score",
    "evidence_source",
    "evidence_class",
    "direction",
    "weight",
)

#: Accepted header spellings, compared in lower case with spaces as underscores.
COLUMN_ALIASES: dict[str, tuple[str, ...]] = {
    "source_gene": (
        "source_gene", "source", "gene_a", "gene1", "gene_1", "node1", "protein1", "protein_a",
        "preferredname_a", "from", "regulator", "tf",
    ),
    "target_gene": (
        "target_gene", "target", "gene_b", "gene2", "gene_2", "node2", "protein2", "protein_b",
        "preferredname_b", "to", "regulated_gene",
    ),
    "interaction_type": (
        "interaction_type", "interaction", "shared_interaction", "edge_type", "type", "mode",
    ),
    "confidence_score": ("confidence_score", "confidence", "combined_score", "score"),
    "evidence_source": ("evidence_source", "evidence", "database", "detection_method"),
    "evidence_class": ("evidence_class", "evidence_type"),
    "direction": ("direction", "directed"),
    "weight": ("weight", "edge_weight", "correlation"),
}  # fmt: skip

MISSING_TOKENS = frozenset({"", "na", "n/a", "nan", "null", "none", "-", "."})

#: Missing-value tokens for identifiers. Case matters: ``na`` and ``nan`` are real
#: Drosophila gene symbols, whereas ``NA`` and ``NaN`` are written by R and pandas.
MISSING_IDENTIFIERS = frozenset({"", "NA", "N/A", "NaN", "null", "NULL", "None", "-", "."})

EXTENSION_FORMATS = {
    ".csv": "csv",
    ".tsv": "tsv",
    ".tab": "tsv",
    ".txt": "text",
    ".edgelist": "edgelist",
    ".edges": "edgelist",
    ".sif": "sif",
    ".graphml": "graphml",
    ".xml": "graphml",
    ".gml": "gml",
    ".json": "json",
    ".cyjs": "json",
    ".mitab": "mitab",
}
INPUT_FORMATS = (
    "auto", "csv", "tsv", "edgelist", "sif", "graphml", "gml", "json",
    "string", "biogrid", "mitab",
)  # fmt: skip

_CYTOSCAPE_NAME = re.compile(r"^(?P<source>.+?) \((?P<type>.*?)\) (?P<target>.+)$")


@dataclass(frozen=True)
class Issue:
    """One finding about the input data."""

    severity: str  # "error", "warning" or "info"
    code: str
    message: str
    line: int | None = None
    record_id: int | None = None
    raw: str | None = None


@dataclass
class InteractionTable:
    """Interaction records as read, before validation.

    ``records`` holds the canonical columns, ``record_id``, ``line``, ``dataset`` and any
    extra input columns unchanged. Lines that could not become a record are kept in
    ``malformed`` with their text.
    """

    records: pd.DataFrame
    name: str
    path: str | None = None
    sha256: str | None = None
    input_format: str = "table"
    nodes: dict[str, dict[str, Any]] = field(default_factory=dict)
    malformed: list[Issue] = field(default_factory=list)
    notes: list[Issue] = field(default_factory=list)

    @property
    def extra_columns(self) -> list[str]:
        """Input columns that have no canonical meaning but are preserved."""
        known = {*CANONICAL_COLUMNS, "record_id", "line", "dataset"}
        return [column for column in self.records.columns if column not in known]


def is_missing(value: Any) -> bool:
    """Return True for None, NaN and the usual textual missing-value tokens."""
    if value is None:
        return True
    if isinstance(value, float) and np.isnan(value):
        return True
    return str(value).strip().lower() in MISSING_TOKENS


def is_missing_identifier(value: Any) -> bool:
    """Return True when a gene identifier is absent (case-sensitive tokens)."""
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return True
    return str(value).strip() in MISSING_IDENTIFIERS


def open_text(path: Path) -> io.StringIO:
    """Read a plain or gzip-compressed UTF-8 file into memory."""
    if not path.exists():
        raise InputError(f"File not found: {path}")
    if path.is_dir():
        raise InputError(f"Expected a file but found a directory: {path}")
    try:
        data = path.read_bytes()
        if path.suffix.lower() == ".gz":
            data = gzip.decompress(data)
        text = data.decode("utf-8-sig")
    except (OSError, UnicodeDecodeError, EOFError) as exc:
        raise InputError(f"Cannot read {path} as UTF-8 text: {exc}") from exc
    return io.StringIO(text, newline="")


def detect_format(path: Path) -> str:
    """Infer the input format from the file extension."""
    suffixes = [suffix.lower() for suffix in path.suffixes]
    if suffixes and suffixes[-1] == ".gz":
        suffixes.pop()
    suffix = suffixes[-1] if suffixes else ""
    if suffix not in EXTENSION_FORMATS:
        raise InputError(
            f"Cannot infer the format of {path.name!r}. Set the input format explicitly "
            f"({', '.join(INPUT_FORMATS[1:])})."
        )
    return EXTENSION_FORMATS[suffix]


def _normalise_header(name: str) -> str:
    return re.sub(r"\s+", "_", name.strip().lstrip("#").strip().lower())


def map_columns(
    header: list[str], column_map: Mapping[str, str] | None = None
) -> tuple[dict[str, str], list[Issue]]:
    """Map canonical field names to the input header.

    ``column_map`` (canonical name to input name) takes priority over the alias table.
    """
    notes: list[Issue] = []
    mapping: dict[str, str] = {}
    for canonical, original in (column_map or {}).items():
        if canonical not in CANONICAL_COLUMNS:
            raise InputError(f"Unknown canonical column {canonical!r} in the column map.")
        if original not in header:
            raise InputError(f"Column {original!r} (mapped to {canonical}) is not in the file.")
        mapping[canonical] = original
    normalised = {_normalise_header(name): name for name in reversed(header)}
    for canonical, aliases in COLUMN_ALIASES.items():
        if canonical in mapping:
            continue
        taken = set(mapping.values())
        matches = [normalised[a] for a in aliases if a in normalised and normalised[a] not in taken]
        if matches:
            mapping[canonical] = matches[0]
            if len(matches) > 1:
                notes.append(
                    Issue(
                        "info",
                        "ambiguous_column",
                        f"{canonical} was read from column {matches[0]!r}; also available: "
                        f"{', '.join(repr(m) for m in matches[1:])} (kept as extra columns).",
                    )
                )
    return mapping, notes


def _iter_rows(handle: io.StringIO, delimiter: str) -> Iterator[tuple[int, list[str]]]:
    reader = csv.reader(handle, delimiter=delimiter, strict=False)
    while True:
        first = reader.line_num + 1
        try:
            row = next(reader)
        except StopIteration:
            return
        except csv.Error as exc:
            raise InputError(f"Line {first}: {exc}") from exc
        yield first, row


def read_rows(path: Path, delimiter: str) -> tuple[list[str], list[tuple[int, list[str]]], list[Issue]]:
    """Read a delimited table with a header row.

    Lines starting with ``#`` before the header are comments, unless they contain the
    delimiter and are followed by data with the same number of fields.
    """
    rows = [(n, r) for n, r in _iter_rows(open_text(path), delimiter) if any(c.strip() for c in r)]
    if not rows:
        raise InputError(f"{path.name} is empty.")
    position = 0
    while position < len(rows) - 1:
        cells = rows[position][1]
        is_comment = cells[0].lstrip().startswith("#")
        if not is_comment or (len(cells) > 1 and len(cells) == len(rows[position + 1][1])):
            break
        position += 1
    header = [cell.strip() for cell in rows[position][1]]
    duplicated = sorted({name for name in header if name and header.count(name) > 1})
    if duplicated:
        raise InputError(f"{path.name} has duplicated column names: {', '.join(duplicated)}.")
    body = rows[position + 1 :]
    malformed: list[Issue] = []
    good: list[tuple[int, list[str]]] = []
    for line, cells in body:
        if len(cells) != len(header):
            malformed.append(
                Issue(
                    "error",
                    "field_count",
                    f"Expected {len(header)} fields, found {len(cells)}.",
                    line=line,
                    raw=delimiter.join(cells),
                )
            )
        else:
            good.append((line, [cell.strip() for cell in cells]))
    return header, good, malformed


def _finalise(rows: list[dict[str, Any]], name: str) -> pd.DataFrame:
    extra: list[str] = []
    for row in rows:
        extra.extend(k for k in row if k not in CANONICAL_COLUMNS and k != "line" and k not in extra)
    columns = [*CANONICAL_COLUMNS, "line", *extra]
    data = {column: [row.get(column) for row in rows] for column in columns}
    frame = pd.DataFrame(data, columns=columns, dtype=object)
    frame.insert(0, "record_id", range(1, len(frame) + 1))
    frame.insert(1, "dataset", name)
    return frame


def _split_edge_name(name: str, interaction: str | None) -> re.Match[str] | None:
    """Split ``source (interaction) target``; a known interaction resolves extra brackets."""
    if interaction:
        exact = rf"^(?P<source>.+?) \((?P<type>{re.escape(interaction)})\) (?P<target>.+)$"
        if match := re.match(exact, name):
            return match
    return _CYTOSCAPE_NAME.match(name)


def _parse_table(
    path: Path, delimiter: str, column_map: Mapping[str, str] | None, name: str
) -> InteractionTable:
    header, body, malformed = read_rows(path, delimiter)
    mapping, notes = map_columns(header, column_map)
    cytoscape_name: int | None = None
    if "source_gene" not in mapping or "target_gene" not in mapping:
        lowered = [_normalise_header(column) for column in header]
        for candidate in ("shared_name", "name"):
            if candidate in lowered:
                index = lowered.index(candidate)
                if body and _CYTOSCAPE_NAME.match(body[0][1][index]):
                    cytoscape_name = index
                    break
        if cytoscape_name is None:
            raise InputError(
                f"{path.name}: no source and target gene columns were recognised. "
                f"Found columns: {', '.join(header)}. Rename them to source_gene and "
                "target_gene, supply a column map, or use the edgelist format for "
                "files without a header."
            )
    reverse = {original: canonical for canonical, original in mapping.items()}
    rows: list[dict[str, Any]] = []
    for line, cells in body:
        row: dict[str, Any] = {"line": line}
        for column, cell in zip(header, cells, strict=True):
            key = reverse.get(column, column)
            if key == "line" or key in {"record_id", "dataset"}:
                key = f"input_{key}"
            absent = is_missing_identifier if key in {"source_gene", "target_gene"} else is_missing
            row[key] = None if absent(cell) else cell
        if cytoscape_name is not None:
            match = _split_edge_name(cells[cytoscape_name], row.get("interaction_type"))
            if match is None:
                malformed.append(
                    Issue(
                        "error",
                        "cytoscape_name",
                        "Edge name does not follow 'source (interaction) target'.",
                        line=line,
                        raw=delimiter.join(cells),
                    )
                )
                continue
            row["source_gene"] = match["source"]
            row["target_gene"] = match["target"]
            row["interaction_type"] = row.get("interaction_type") or match["type"] or None
        rows.append(row)
    return InteractionTable(_finalise(rows, name), name, malformed=malformed, notes=notes)


def _parse_edgelist(path: Path, name: str) -> InteractionTable:
    """Read headerless ``source target [weight]`` lines split on whitespace or commas."""
    rows: list[dict[str, Any]] = []
    malformed: list[Issue] = []
    for number, text in enumerate(open_text(path).read().splitlines(), start=1):
        stripped = text.strip()
        if not stripped or stripped.startswith("#"):
            continue
        cells = [cell for cell in re.split(r"[\s,]+", stripped) if cell]
        if len(cells) not in (2, 3):
            malformed.append(
                Issue(
                    "error",
                    "field_count",
                    f"An edge list line needs 2 or 3 fields, found {len(cells)}.",
                    line=number,
                    raw=text,
                )
            )
            continue
        rows.append(
            {
                "line": number,
                "source_gene": cells[0],
                "target_gene": cells[1],
                "weight": cells[2] if len(cells) == 3 else None,
            }
        )
    return InteractionTable(_finalise(rows, name), name, malformed=malformed)


def _parse_sif(path: Path, name: str) -> InteractionTable:
    """Read Cytoscape SIF. A single field on a line declares an isolated node."""
    rows: list[dict[str, Any]] = []
    malformed: list[Issue] = []
    nodes: dict[str, dict[str, Any]] = {}
    for number, text in enumerate(open_text(path).read().splitlines(), start=1):
        if not text.strip():
            continue
        cells = [c.strip() for c in (text.split("\t") if "\t" in text else text.split())]
        cells = [cell for cell in cells if cell]
        if len(cells) == 1:
            nodes[cells[0]] = {}
        elif len(cells) == 2:
            malformed.append(Issue("error", "field_count", "SIF line has no target.", line=number, raw=text))
        else:
            rows.extend(
                {
                    "line": number,
                    "source_gene": cells[0],
                    "interaction_type": cells[1],
                    "target_gene": target,
                }
                for target in cells[2:]
            )
    return InteractionTable(_finalise(rows, name), name, nodes=nodes, malformed=malformed)


def _node_label(node: Any, attributes: Mapping[str, Any], id_attribute: str | None) -> str:
    if id_attribute:
        value = attributes.get(id_attribute)
        if is_missing(value):
            raise InputError(f"Node {node!r} has no attribute {id_attribute!r}.")
        return str(value)
    return str(node)


def table_from_graph(graph: nx.Graph, name: str, id_attribute: str | None = None) -> InteractionTable:
    """Convert a NetworkX graph to interaction records without losing attributes."""
    labels = {n: _node_label(n, data, id_attribute) for n, data in graph.nodes(data=True)}
    if len(set(labels.values())) != len(labels):
        raise InputError(f"Attribute {id_attribute!r} does not identify nodes uniquely.")
    direction = "directed" if graph.is_directed() else "undirected"
    rows: list[dict[str, Any]] = []
    notes: list[Issue] = []
    for source, target, data in graph.edges(data=True):
        mapping, found = map_columns(
            [str(key) for key in data if str(key).lower() not in {"source", "target"}]
        )
        reverse = {original: canonical for canonical, original in mapping.items()}
        row: dict[str, Any] = {
            reverse.get(str(key), str(key)): (None if is_missing(value) else value)
            for key, value in data.items()
        }
        row = {(f"input_{k}" if k in {"line", "record_id", "dataset"} else k): v for k, v in row.items()}
        row["source_gene"], row["target_gene"] = labels[source], labels[target]
        # The graph itself is authoritative for direction in network files.
        row["direction"] = direction
        rows.append(row)
        notes = notes or found
    nodes = {
        labels[node]: {str(k): v for k, v in data.items() if not is_missing(v)}
        for node, data in graph.nodes(data=True)
    }
    return InteractionTable(_finalise(rows, name), name, nodes=nodes, notes=notes)


def _parse_graph_file(path: Path, kind: str, name: str, id_attribute: str | None) -> InteractionTable:
    text = open_text(path).read()
    try:
        if kind == "graphml":
            graph = nx.parse_graphml(text, node_type=str)
        else:
            graph = nx.parse_gml(text.splitlines(), label="label" if "label" in text else "id")
    except Exception as exc:  # the NetworkX readers raise many unrelated types
        raise InputError(f"{path.name} is not valid {kind.upper()}: {exc}") from exc
    return table_from_graph(graph, name, id_attribute)


def _json_elements(data: Any) -> tuple[list[Any], list[Any], bool]:
    """Return nodes, edges and directedness from node-link or Cytoscape.js JSON."""
    if isinstance(data, dict) and "elements" in data:
        elements = data["elements"]
        attributes = data.get("data")
        attributes = attributes if isinstance(attributes, dict) else {}
        directed = bool(data.get("directed", attributes.get("directed", False)))
        if isinstance(elements, dict):
            nodes, edges = elements.get("nodes", []), elements.get("edges", [])
        else:
            edges = [e for e in elements if "source" in e.get("data", {})]
            nodes = [e for e in elements if "source" not in e.get("data", {})]
        return [n.get("data", {}) for n in nodes], [e.get("data", {}) for e in edges], directed
    if isinstance(data, dict) and "nodes" in data:
        edges = data.get("links", data.get("edges"))
        if edges is not None:
            return data["nodes"], edges, bool(data.get("directed", False))
    raise InputError(
        "JSON must be node-link data ('nodes' with 'links' or 'edges') or Cytoscape.js data ('elements')."
    )


def _parse_json(path: Path, name: str, id_attribute: str | None) -> InteractionTable:
    try:
        data = json.loads(open_text(path).read())
        nodes, edges, directed = _json_elements(data)
        graph: nx.Graph = nx.MultiDiGraph() if directed else nx.MultiGraph()
        for node in nodes:
            attributes = dict(node) if isinstance(node, dict) else {"id": node}
            identifier = attributes.pop("id", attributes.get("name"))
            if identifier is None:
                raise InputError(f"{path.name}: a node has neither 'id' nor 'name'.")
            graph.add_node(str(identifier), **{str(k): v for k, v in attributes.items()})
        for edge in edges:
            if "source" not in edge or "target" not in edge:
                raise InputError(f"{path.name}: an edge lacks 'source' or 'target'.")
            attributes = {str(k): v for k, v in edge.items() if k not in {"source", "target", "key"}}
            source, target = str(edge["source"]), str(edge["target"])
            graph.add_edges_from([(source, target, attributes)])
    except (json.JSONDecodeError, AttributeError, TypeError) as exc:
        raise InputError(f"{path.name} is not a usable JSON network: {exc}") from exc
    return table_from_graph(graph, name, id_attribute)


def read_interactions(
    path: str | Path,
    input_format: str = "auto",
    column_map: Mapping[str, str] | None = None,
    name: str | None = None,
    id_attribute: str | None = None,
) -> InteractionTable:
    """Read any supported interaction or network file.

    Args:
        path: Input file; ``.gz`` compression is accepted.
        input_format: One of :data:`INPUT_FORMATS`.
        column_map: Canonical field name to input column name, for tables.
        name: Dataset name; defaults to the file name without extensions.
        id_attribute: Node attribute that holds the gene identifier, for network files.
    """
    path = Path(path)
    if input_format not in INPUT_FORMATS:
        raise InputError(f"Unknown input format {input_format!r}.")
    label = name or path.name.split(".")[0]
    kind = detect_format(path) if input_format == "auto" else input_format
    if kind == "text":
        kind = _classify_text(path)
    if kind in {"string", "biogrid", "mitab"}:
        from genenetwork import integrations

        table = integrations.READERS[kind](path, label)
    elif kind in {"csv", "tsv"}:
        table = _parse_table(path, "," if kind == "csv" else "\t", column_map, label)
    elif kind == "edgelist":
        table = _parse_edgelist(path, label)
    elif kind == "sif":
        table = _parse_sif(path, label)
    elif kind == "json":
        table = _parse_json(path, label, id_attribute)
    else:
        table = _parse_graph_file(path, kind, label, id_attribute)
    table.path = str(path)
    table.sha256 = sha256_file(path)
    table.input_format = kind
    if table.records.empty and not table.nodes:
        raise InputError(f"{path.name} contains no usable interaction records.")
    return table


def _classify_text(path: Path) -> str:
    """Tell a tab-separated table with a known header from a plain edge list."""
    for line in open_text(path):
        if line.strip():
            mapping, _ = map_columns([cell.strip() for cell in line.rstrip("\r\n").split("\t")])
            return "tsv" if {"source_gene", "target_gene"} <= mapping.keys() else "edgelist"
    raise InputError(f"{path.name} is empty.")


@dataclass
class ExpressionMatrix:
    """Expression values with genes as rows and samples as columns."""

    values: pd.DataFrame
    path: str | None = None
    sha256: str | None = None
    issues: list[Issue] = field(default_factory=list)


def read_expression(path: str | Path, genes_as: str = "rows") -> ExpressionMatrix:
    """Read a normalised expression matrix.

    Args:
        path: CSV or TSV file whose first column and first row hold identifiers.
        genes_as: ``"rows"`` or ``"columns"``. The orientation is never guessed.
    """
    path = Path(path)
    if genes_as not in {"rows", "columns"}:
        raise InputError("genes_as must be 'rows' or 'columns'.")
    kind = detect_format(path)
    if kind not in {"csv", "tsv", "text"}:
        raise InputError("Expression matrices must be CSV or TSV files.")
    header, body, malformed = read_rows(path, "," if kind == "csv" else "\t")
    if malformed:
        first = malformed[0]
        raise InputError(f"{path.name}, line {first.line}: {first.message}")
    if len(header) < 2 or not body:
        raise InputError(f"{path.name} needs an identifier column and at least one value column.")
    labels = [cells[0] for _, cells in body]
    values = np.full((len(body), len(header) - 1), np.nan)
    for i, (line, cells) in enumerate(body):
        for j, cell in enumerate(cells[1:]):
            if is_missing(cell):
                continue
            try:
                values[i, j] = float(cell)
            except ValueError:
                raise InputError(
                    f"{path.name}, line {line}, column {header[j + 1]!r}: {cell!r} is not a number."
                ) from None
    frame = pd.DataFrame(values, index=labels, columns=header[1:])
    if genes_as == "columns":
        frame = frame.T
    for axis, axis_labels in (("gene", frame.index), ("sample", frame.columns)):
        if any(is_missing_identifier(label) for label in axis_labels):
            raise InputError(f"{path.name} has an empty {axis} identifier.")
        if axis_labels.has_duplicates:
            repeated = sorted({str(x) for x in axis_labels[axis_labels.duplicated()]})
            raise InputError(
                f"{path.name} has duplicated {axis} identifiers: {', '.join(repeated[:10])}. "
                "Aggregate them before the analysis."
            )
    issues: list[Issue] = []
    infinite = int(np.isinf(frame.to_numpy()).sum())
    if infinite:
        frame = frame.replace([np.inf, -np.inf], np.nan)
        issues.append(Issue("warning", "infinite_expression", f"{infinite} infinite values read as missing."))
    return ExpressionMatrix(frame, str(path), sha256_file(path), issues)


def read_gene_list(path: str | Path) -> list[str]:
    """Read one identifier per line; blank lines and ``#`` comments are skipped."""
    lines = (line.strip() for line in open_text(Path(path)).read().splitlines())
    genes = list(dict.fromkeys(line for line in lines if line and not line.startswith("#")))
    if not genes:
        raise InputError(f"{path} contains no gene identifiers.")
    return genes
