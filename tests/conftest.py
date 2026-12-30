"""Shared helpers: small graphs whose properties can be derived by hand."""

from __future__ import annotations

from pathlib import Path

import networkx as nx
import pytest

from genenetwork.network_builder import BiologicalNetwork, BuildConfig, build_network
from genenetwork.parser import read_interactions, table_from_graph

DATA = Path(__file__).resolve().parent.parent / "data"


def make_network(edges, directed=False, nodes=(), weights=None, name="net", **options) -> BiologicalNetwork:
    """Build a network through the normal pipeline from a list of edges."""
    graph = nx.DiGraph() if directed else nx.Graph()
    graph.add_nodes_from(nodes)
    for i, edge in enumerate(edges):
        attributes = {"weight": weights[i]} if weights else {}
        graph.add_edge(*edge, **attributes)
    return build_network(table_from_graph(graph, name), BuildConfig(**options))


@pytest.fixture
def write(tmp_path):
    """Write text to a temporary file and return its path."""

    def _write(name: str, text: str) -> Path:
        path = tmp_path / name
        path.write_text(text, encoding="utf-8")
        return path

    return _write


@pytest.fixture
def table(write):
    """Return a function that parses TSV text."""

    def _table(text: str, name: str = "t.tsv", **options):
        return read_interactions(write(name, text), **options)

    return _table


@pytest.fixture
def two_triangles():
    """Two triangles joined by the bridge C-D. Modularity of the split is 5/14."""
    return make_network(["AB", "BC", "AC", "CD", "DE", "EF", "DF"])


@pytest.fixture(scope="session")
def karate():
    """Zachary's karate club, a published reference network."""
    graph = nx.karate_club_graph()
    return make_network([(f"N{u:02d}", f"N{v:02d}") for u, v in graph.edges()], name="karate")


@pytest.fixture(scope="session")
def example():
    """The synthetic control network."""
    return build_network(
        read_interactions(DATA / "example_interactions/control.tsv"), BuildConfig(confidence=0.4)
    )
