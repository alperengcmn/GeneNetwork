"""Write networks in standard and Cytoscape-compatible formats."""

from __future__ import annotations

import json
import re
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import networkx as nx

from genenetwork.network_builder import BiologicalNetwork
from genenetwork.utils import ConfigError, to_jsonable, write_table

EXPORT_FORMATS = ("graphml", "gml", "json", "cyjs", "sif", "tsv")


def _portable(graph: nx.Graph, simple_keys: bool = False) -> nx.Graph:
    """Copy a graph with attributes that every format can hold."""

    def clean(data: dict[str, Any]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for key, value in data.items():
            if value is None:
                continue
            name = re.sub(r"[^0-9A-Za-z_]", "_", str(key)) if simple_keys else str(key)
            if simple_keys and not name[0].isalpha():
                name = f"x{name}"
            plain = to_jsonable(value)
            out[name] = plain if isinstance(plain, (str, int, float, bool)) else str(plain)
        return out

    copy: nx.Graph = nx.DiGraph() if graph.is_directed() else nx.Graph()
    copy.add_nodes_from((node, clean(data)) for node, data in graph.nodes(data=True))
    copy.add_edges_from((u, v, clean(data)) for u, v, data in graph.edges(data=True))
    return copy


def export_network(
    network: BiologicalNetwork, directory: Path, stem: str = "network",
    formats: Sequence[str] = EXPORT_FORMATS,
) -> list[Path]:  # fmt: skip
    """Write the network to ``directory`` and return the created files."""
    unknown = sorted(set(formats) - set(EXPORT_FORMATS))
    if unknown:
        raise ConfigError(
            f"Unknown export formats: {', '.join(unknown)}. Choose from {', '.join(EXPORT_FORMATS)}."
        )
    directory.mkdir(parents=True, exist_ok=True)
    paths: list[Path] = []
    for kind in formats:
        path = directory / f"{stem}.{kind}"
        if kind == "graphml":
            nx.write_graphml_xml(_portable(network.graph), path)
        elif kind == "gml":
            nx.write_gml(_portable(network.graph, simple_keys=True), path)
        elif kind == "json":
            data = nx.node_link_data(_portable(network.graph), edges="edges")
            path.write_text(json.dumps(data, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
        elif kind == "cyjs":
            path.write_text(_cytoscape_json(network), encoding="utf-8")
        elif kind == "sif":
            path.write_text(_sif(network), encoding="utf-8")
        else:
            edge_path, node_path = directory / f"{stem}_edges.tsv", directory / f"{stem}_nodes.tsv"
            write_table(network.edge_table(), edge_path)
            write_table(network.node_table(), node_path)
            paths.extend([edge_path, node_path])
            continue
        paths.append(path)
    return paths


def _cytoscape_json(network: BiologicalNetwork) -> str:
    graph = _portable(network.graph)
    nodes = [{"data": {**d, "id": n, "name": n}} for n, d in graph.nodes(data=True)]
    edges = [
        {
            "data": {
                **{k: v for k, v in d.items() if k not in {"source", "target", "id"}},
                "id": f"e{i}", "source": u, "target": v,
                "interaction": d.get("interaction_type") or "interacts_with",
            }
        }
        for i, (u, v, d) in enumerate(graph.edges(data=True), start=1)
    ]  # fmt: skip
    document = {
        "data": {"name": network.name, "shared_name": network.name, "directed": network.directed},
        "directed": network.directed,
        "elements": {"nodes": nodes, "edges": edges},
    }
    return json.dumps(document, indent=1, ensure_ascii=False) + "\n"


def _sif(network: BiologicalNetwork) -> str:
    lines = [
        f"{u}\t{str(d.get('interaction_type') or 'interacts_with').replace(chr(9), ' ')}\t{v}"
        for u, v, d in network.graph.edges(data=True)
    ]
    lines.extend(sorted(nx.isolates(network.graph)))
    return "\n".join(lines) + "\n"
