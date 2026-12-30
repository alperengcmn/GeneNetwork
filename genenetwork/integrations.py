"""Optional database file readers and web service clients.

The readers work offline on files downloaded by the user. The clients are only used when
requested on the command line; no other part of the package opens a connection.
"""

from __future__ import annotations

import json
import re
import urllib.error
import urllib.parse
import urllib.request
from collections.abc import Callable, Iterable, Mapping
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from genenetwork import __version__
from genenetwork.enrichment import RESULT_COLUMNS, EnrichmentResult, hypergeometric_pvalue
from genenetwork.parser import (
    InteractionTable,
    Issue,
    _finalise,
    is_missing,
    open_text,
    read_rows,
)
from genenetwork.utils import ExternalServiceError, InputError, utc_timestamp

STRING_URL = "https://string-db.org/api"
GPROFILER_URL = "https://biit.cs.ut.ee/gprofiler/api/gost/profile/"
TIMEOUT = 60

#: STRING evidence channels and the evidence class each one represents.
_STRING_CHANNELS = {
    "escore": "experimental", "experimental": "experimental", "experiments": "experimental",
    "dscore": "database", "database": "database",
    "nscore": "predicted", "neighborhood": "predicted",
    "fscore": "predicted", "fusion": "predicted",
    "pscore": "predicted", "cooccurence": "predicted",
    "tscore": "predicted", "textmining": "predicted",
    "ascore": "correlation", "coexpression": "correlation",
}  # fmt: skip

Fetcher = Callable[[str, bytes | None, Mapping[str, str]], bytes]


def http_fetch(url: str, data: bytes | None, headers: Mapping[str, str]) -> bytes:
    """Send one HTTPS request and turn every failure into ExternalServiceError."""
    agent = {"User-Agent": f"GeneNetwork/{__version__}", **headers}
    request = urllib.request.Request(url, data=data, headers=agent)
    try:
        with urllib.request.urlopen(request, timeout=TIMEOUT) as response:
            body: bytes = response.read()
            return body
    except urllib.error.HTTPError as exc:
        raise ExternalServiceError(f"{url} answered with HTTP status {exc.code}.") from exc
    except (urllib.error.URLError, TimeoutError, OSError) as exc:
        raise ExternalServiceError(f"{url} could not be reached: {exc}") from exc


def dominant_string_class(row: Mapping[str, Any]) -> str:
    """Return the class of the highest-scoring STRING channel.

    The combined score mixes channels, so the class only names the strongest one. Ties go
    to experimental, then database, predicted and correlation. Files without channel
    columns are classed as database-derived.
    """
    best, label = 0.0, "database"
    order = {"experimental": 0, "database": 1, "predicted": 2, "correlation": 3}
    for channel, evidence in sorted(_STRING_CHANNELS.items(), key=lambda item: order[item[1]]):
        value = row.get(channel)
        if not is_missing(value) and float(str(value)) > best:
            best, label = float(str(value)), evidence
    return label


def read_string(path: Path, name: str) -> InteractionTable:
    """Read a STRING links file or a table exported from the STRING website or API."""
    first = next((line for line in open_text(path) if line.strip()), "")
    header, body, malformed = read_rows(path, "\t" if "\t" in first else " ")
    clean = [column.lstrip("#").strip() for column in header]
    lookup = {column.lower(): i for i, column in enumerate(clean)}

    def pick(*options: str) -> int | None:
        return next((lookup[option] for option in options if option in lookup), None)

    source = pick("preferredname_a", "protein1", "node1")
    target = pick("preferredname_b", "protein2", "node2")
    score = pick("combined_score", "score")
    if source is None or target is None or score is None:
        raise InputError(f"{path.name} is not a STRING table; columns: {', '.join(clean)}.")
    rows: list[dict[str, Any]] = []
    seen: dict[tuple[str, str], str] = {}
    mirrored = 0
    for line, cells in body:
        a, b, value = cells[source], cells[target], cells[score]
        if seen.get((b, a)) == value:
            mirrored += 1
            continue
        seen[(a, b)] = value
        channels = {clean[i].lower(): cells[i] for i in range(len(cells))}
        row: dict[str, Any] = {
            clean[i]: (None if is_missing(cell) else cell)
            for i, cell in enumerate(cells)
            if i not in {source, target, score}
        }
        row.update(
            line=line,
            source_gene=a,
            target_gene=b,
            confidence_score=value,
            evidence_source="STRING",
            evidence_class=dominant_string_class(channels),
            interaction_type="functional_association",
            direction="undirected",
        )
        rows.append(row)
    notes = [
        Issue(
            "info",
            "string_combined_score",
            "STRING combined scores integrate several evidence channels, including "
            "co-expression and text mining. They are not proof of physical binding.",
        )
    ]
    if mirrored:
        notes.append(
            Issue(
                "info",
                "string_mirrored",
                f"{mirrored} lines repeat a pair in reverse order with the same score, as is "
                "usual in STRING files. Each pair is counted once.",
            )
        )
    return InteractionTable(_finalise(rows, name), name, malformed=malformed, notes=notes)


def read_biogrid(path: Path, name: str) -> InteractionTable:
    """Read BioGRID TAB 3.0. Physical interactions are undirected, genetic ones too."""
    header, body, malformed = read_rows(path, "\t")
    clean = [column.lstrip("#").strip() for column in header]
    required = {
        "Official Symbol Interactor A", "Official Symbol Interactor B", "Experimental System",
        "Experimental System Type",
    }  # fmt: skip
    if not required <= set(clean):
        raise InputError(
            f"{path.name} is not a BioGRID TAB 3.0 file; missing columns: "
            f"{', '.join(sorted(required - set(clean)))}."
        )
    keep = {
        "#BioGRID Interaction ID": "biogrid_id", "BioGRID Interaction ID": "biogrid_id",
        "Publication Source": "publication", "Throughput": "throughput",
        "Score": "biogrid_score", "Organism ID Interactor A": "taxon_a",
        "Organism ID Interactor B": "taxon_b",
    }  # fmt: skip
    rows = []
    for line, cells in body:
        record = dict(zip(clean, cells, strict=True))
        row: dict[str, Any] = {
            new: (None if is_missing(record[old]) else record[old])
            for old, new in keep.items()
            if old in record
        }
        row.update(
            line=line,
            source_gene=record["Official Symbol Interactor A"],
            target_gene=record["Official Symbol Interactor B"],
            interaction_type=f"{record['Experimental System Type']} interaction",
            evidence_source=f"BioGRID: {record['Experimental System']}",
            evidence_class="experimental",
            direction="undirected",
        )
        rows.append(row)
    notes = [
        Issue(
            "info",
            "biogrid_score",
            "BioGRID scores come from different studies and are not comparable, so they are "
            "kept as metadata and not used as confidence.",
        )
    ]
    return InteractionTable(_finalise(rows, name), name, malformed=malformed, notes=notes)


def _mitab_gene(aliases: str, identifier: str) -> str:
    match = re.search(r"uniprotkb:\"?([^|(\"]+)\"?\(gene name\)", aliases)
    return match[1] if match else identifier.split("|")[0].partition(":")[2] or identifier


def _mitab_label(value: str) -> str | None:
    match = re.search(r"\(([^()]*(?:\([^()]*\))?[^()]*)\)", value.split("|")[0])
    return match[1] if match else (None if is_missing(value) else value)


def read_mitab(path: Path, name: str) -> InteractionTable:
    """Read PSI-MITAB 2.5 or later, as exported by IntAct.

    MITAB 2.7 can mark records as negative, which means that an interaction was tested and
    not found. Those never become edges; they are listed in the audit instead.
    """
    rows: list[dict[str, Any]] = []
    malformed: list[Issue] = []
    for line, text in enumerate(open_text(path).read().splitlines(), start=1):
        if not text.strip() or text.startswith("#"):
            continue
        cells = text.split("\t")
        if len(cells) < 15:
            message = f"A MITAB line needs at least 15 fields, found {len(cells)}."
            malformed.append(Issue("error", "field_count", message, line=line, raw=text))
            continue
        if len(cells) > 35 and cells[35].strip().lower() == "true":
            message = "Negative record: the study reports that these molecules do not interact."
            malformed.append(Issue("warning", "negative_interaction", message, line=line, raw=text))
            continue
        score = re.search(r"intact-miscore:([0-9.]+)", cells[14])
        rows.append(
            {
                "line": line,
                "source_gene": _mitab_gene(cells[4], cells[0]),
                "target_gene": _mitab_gene(cells[5], cells[1]),
                "interaction_type": _mitab_label(cells[11]),
                "confidence_score": score[1] if score else None,
                "evidence_source": f"{_mitab_label(cells[12])}: {_mitab_label(cells[6])}",
                "evidence_class": "experimental",
                "direction": "undirected",
                "publication": None if is_missing(cells[8]) else cells[8],
                "accession_a": cells[0],
                "accession_b": cells[1],
            }
        )
    return InteractionTable(_finalise(rows, name), name, malformed=malformed)


READERS: dict[str, Callable[[Path, str], InteractionTable]] = {
    "string": read_string,
    "biogrid": read_biogrid,
    "mitab": read_mitab,
}


def fetch_string_network(
    genes: Iterable[str],
    species: int,
    output: Path,
    required_score: int = 400,
    network_type: str = "functional",
    fetch: Fetcher = http_fetch,
) -> dict[str, Any]:
    """Download a STRING network for a gene list and save it unchanged.

    The answer is written to ``output`` so that the analysis can be repeated offline. The
    returned dictionary holds the STRING version, query and retrieval time.
    """
    identifiers = list(dict.fromkeys(genes))
    if not identifiers:
        raise InputError("No genes were given for the STRING query.")
    if not 0 <= required_score <= 1000:
        raise InputError("required_score must be between 0 and 1000.")
    if network_type not in {"functional", "physical"}:
        raise InputError("network_type must be 'functional' or 'physical'.")
    try:
        version_text = fetch(f"{STRING_URL}/tsv/version", None, {}).decode()
        version = version_text.splitlines()[1].split("\t")[0]
    except (IndexError, UnicodeDecodeError) as exc:
        raise ExternalServiceError("STRING returned an unexpected version answer.") from exc
    query = urllib.parse.urlencode(
        {
            "identifiers": "\r".join(identifiers),
            "species": species,
            "required_score": required_score,
            "network_type": network_type,
            "caller_identity": "GeneNetwork",
        }
    ).encode()
    body = fetch(f"{STRING_URL}/tsv/network", query, {})
    if not body.startswith(b"stringId_A"):
        raise ExternalServiceError("STRING returned an unexpected answer.")
    output.write_bytes(body)
    return {
        "database": "STRING",
        "version": version,
        "species": species,
        "required_score": required_score,
        "network_type": network_type,
        "genes": identifiers,
        "retrieved": utc_timestamp(),
        "file": str(output),
    }


def gprofiler_enrichment(
    queries: Mapping[str, Iterable[str]],
    organism: str,
    background: Iterable[str] | None = None,
    sources: Iterable[str] = ("GO:BP", "GO:MF", "GO:CC", "REAC"),
    alpha: float = 0.05,
    fetch: Fetcher = http_fetch,
) -> EnrichmentResult:
    """Run g:GOSt with Benjamini-Hochberg correction.

    The service returns adjusted p-values only. Raw p-values are recomputed locally from
    the returned counts with the same hypergeometric test. g:Profiler corrects within each
    query and data source.
    """
    lists = {str(label): sorted(set(genes)) for label, genes in queries.items()}
    if not any(lists.values()):
        raise InputError("No genes were given for the enrichment query.")
    wanted = list(sources)
    payload: dict[str, Any] = {
        "organism": organism,
        "query": lists,
        "sources": wanted,
        "user_threshold": alpha,
        "significance_threshold_method": "fdr",
        "no_evidences": False,
        "domain_scope": "annotated",
    }
    if background is not None:
        payload["domain_scope"] = "custom"
        payload["background"] = sorted(set(background))
    raw = fetch(GPROFILER_URL, json.dumps(payload).encode(), {"Content-Type": "application/json"})
    try:
        answer = json.loads(raw)
        meta = answer["meta"]
        rows = [_gprofiler_row(item, meta) for item in answer["result"]]
    except (ValueError, KeyError, TypeError) as exc:
        raise ExternalServiceError(f"g:Profiler returned an unexpected answer: {exc!r}") from exc
    table = pd.DataFrame(rows, columns=RESULT_COLUMNS)
    if len(table):
        table = table.sort_values(["p_adjusted", "p_value", "query", "term_id"], ignore_index=True)
    notes = ["Raw p-values were recomputed from the counts returned by g:Profiler."]
    failed = meta.get("genes_metadata", {}).get("failed", [])
    if failed:
        notes.append(f"g:Profiler did not recognise: {', '.join(map(str, failed))}.")
    return EnrichmentResult(
        table,
        {
            "test": "one-sided hypergeometric (g:GOSt)",
            "correction": "bh",
            "correction_scope": "query and data source",
            "alpha": alpha,
            "background": "user supplied" if background is not None else "all annotated genes",
            "sources": wanted,
            "returned": "significant terms only",
        },
        {
            "source": "g:Profiler",
            "version": meta.get("version"),
            "retrieved": meta.get("timestamp"),
            "organism": organism,
        },
        notes,
    )


def _gprofiler_row(item: Mapping[str, Any], meta: Mapping[str, Any]) -> dict[str, Any]:
    mapping = meta["genes_metadata"]["query"][item["query"]]
    symbols: dict[str, str] = {}
    for symbol, identifiers in mapping["mapping"].items():
        for identifier in identifiers:
            symbols.setdefault(identifier, symbol)
    hits = [
        symbols.get(identifier, identifier)
        for identifier, evidence in zip(mapping["ensgs"], item["intersections"], strict=True)
        if evidence
    ]
    k, n = int(item["intersection_size"]), int(item["query_size"])
    big_k, big_n = int(item["term_size"]), int(item["effective_domain_size"])
    return {
        "query": item["query"],
        "category": item["source"],
        "term_id": item["native"],
        "term_name": item["name"],
        "overlap": k,
        "query_size": n,
        "term_size": big_k,
        "background_size": big_n,
        "enrichment_ratio": (k / n) / (big_k / big_n) if n and big_k else np.nan,
        "p_value": hypergeometric_pvalue(k, n, big_k, big_n),
        "p_adjusted": float(item["p_value"]),
        "significant": bool(item["significant"]),
        "overlap_genes": ";".join(sorted(hits)),
    }
