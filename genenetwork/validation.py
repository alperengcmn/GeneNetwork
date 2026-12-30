"""Validation of interaction records.

Every record keeps a ``status``: ``valid`` or the reason it cannot be used. Nothing is
dropped here, so the record audit always adds up to the number of input records.
"""

from __future__ import annotations

import math
import re
from collections import Counter
from dataclasses import dataclass, field
from typing import Any

import pandas as pd

from genenetwork.parser import InteractionTable, Issue, is_missing, is_missing_identifier
from genenetwork.utils import ConfigError

EVIDENCE_CLASSES = ("experimental", "database", "predicted", "unspecified", "correlation")

#: Keyword rules for evidence classes, tried in order when no evidence_class is given.
_EVIDENCE_RULES: tuple[tuple[str, re.Pattern[str]], ...] = (
    ("correlation", re.compile(r"co-?_?\s?-?express|correlat|pearson|spearman|wgcna", re.I)),
    ("predicted", re.compile(r"predict|text.?mining|motif|homolog|interolog|inferred", re.I)),
    (
        "experimental",
        re.compile(
            r"experiment|two.?hybrid|\by2h\b|affinity|co-?ip\b|immunoprecip|chip.?(seq|chip)?\b"
            r"|crispr|knock|pull.?down|crystal|cross.?link|emsa|reporter assay",
            re.I,
        ),
    ),
    (
        "database",
        re.compile(
            r"database|curated|string|biogrid|intact|\bmint\b|\bdip\b|hprd|kegg|reactome|trrust"
            r"|regnetwork|omnipath|signor|corum",
            re.I,
        ),
    ),
)
_DIRECTIONS = {
    "directed": "forward", "forward": "forward", "true": "forward", "1": "forward",
    "->": "forward", "yes": "forward",
    "reverse": "reverse", "backward": "reverse", "<-": "reverse",
    "undirected": "undirected", "false": "undirected", "0": "undirected", "no": "undirected",
    "both": "undirected", "bidirectional": "undirected", "--": "undirected", "<->": "undirected",
}  # fmt: skip
_POSITIVE = re.compile(r"activat|induc|up-?regulat|stimulat|positive", re.I)
_NEGATIVE = re.compile(r"repress|inhibit|down-?regulat|silenc|negative", re.I)
_EXCEL_DATE = re.compile(
    r"^(\d{1,2}-(jan|feb|mar|apr|may|jun|jul|aug|sep|oct|nov|dec)|\d{4}-\d{2}-\d{2}.*)$", re.I
)
_CONTROL = re.compile(r"[\x00-\x1f\x7f]")


@dataclass
class ValidatedInteractions:
    """Typed records with a status column, plus all issues found."""

    records: pd.DataFrame
    issues: list[Issue] = field(default_factory=list)
    malformed: list[Issue] = field(default_factory=list)

    def summary(self) -> dict[str, Any]:
        """Return counts by status and by issue code."""
        status = Counter(self.records["status"]) if len(self.records) else Counter()
        return {
            "records": len(self.records),
            "malformed_lines": len(self.malformed),
            "status": dict(sorted(status.items())),
            "issues": dict(sorted(Counter(i.code for i in self.issues).items())),
        }


def classify_evidence(evidence_class: Any, evidence_source: Any, interaction_type: Any) -> str:
    """Assign one evidence class.

    An explicit class wins. Otherwise keywords in the evidence source, then in the
    interaction type, are used. Interaction types can only show correlation or
    prediction: "physical" says what is claimed, not how it is supported.
    """
    if not is_missing(evidence_class):
        text = str(evidence_class).strip().lower()
        if text in EVIDENCE_CLASSES:
            return text
        for label, pattern in _EVIDENCE_RULES:
            if pattern.search(text):
                return label
        return "unspecified"
    if not is_missing(interaction_type):
        for label, pattern in _EVIDENCE_RULES[:2]:
            if pattern.search(str(interaction_type)):
                return label
    if not is_missing(evidence_source):
        for label, pattern in _EVIDENCE_RULES:
            if pattern.search(str(evidence_source)):
                return label
    return "unspecified"


def interaction_sign(interaction_type: Any) -> int:
    """Return +1 for activating, -1 for repressing and 0 for unsigned types."""
    if is_missing(interaction_type):
        return 0
    text = str(interaction_type)
    positive, negative = bool(_POSITIVE.search(text)), bool(_NEGATIVE.search(text))
    return 0 if positive == negative else (1 if positive else -1)


def parse_number(value: Any) -> float | None:
    """Return a finite float, None for missing, NaN for text that is not a number."""
    if is_missing(value):
        return None
    try:
        number = float(value)
    except (TypeError, ValueError):
        return math.nan
    return number if math.isfinite(number) else math.nan


def clean_identifier(value: Any, case: str) -> str | None:
    """Trim an identifier and optionally convert it to upper case."""
    if is_missing_identifier(value):
        return None
    text = re.sub(r"\s+", " ", str(value)).strip()
    return text.upper() if case == "upper" else text


def validate_interactions(
    table: InteractionTable, confidence_scale: float = 1.0, identifier_case: str = "preserve"
) -> ValidatedInteractions:
    """Check identifiers, scores, weights and directions.

    Args:
        table: Parsed records.
        confidence_scale: Upper bound of the confidence column. Scores are divided by it,
            so STRING combined scores (0-1000) use ``1000``.
        identifier_case: ``"preserve"`` or ``"upper"``.
    """
    if not confidence_scale > 0:
        raise ConfigError("confidence_scale must be positive.")
    if identifier_case not in {"preserve", "upper"}:
        raise ConfigError("identifier_case must be 'preserve' or 'upper'.")
    issues: list[Issue] = [*table.malformed, *table.notes]
    frame = table.records.copy()
    statuses: list[str] = []
    typed: dict[str, list[Any]] = {
        key: []
        for key in (
            "source_gene", "target_gene", "confidence_score", "weight", "direction",
            "evidence_class", "sign",
        )
    }  # fmt: skip
    too_large = 0

    for row in table.records.itertuples(index=False):
        record: Any = row
        line = None if is_missing(record.line) else int(record.line)

        def flag(
            severity: str, code: str, message: str, line: int | None = line, rid: int = record.record_id
        ) -> None:
            issues.append(Issue(severity, code, message, line=line, record_id=rid))

        status = "valid"
        source = clean_identifier(record.source_gene, identifier_case)
        target = clean_identifier(record.target_gene, identifier_case)
        if source is None or target is None:
            status = "missing_identifier"
            flag("error", status, "Source or target gene is missing.")
        elif _CONTROL.search(source) or _CONTROL.search(target):
            status = "invalid_identifier"
            flag("error", status, "Identifier contains control characters.")
        else:
            for gene in (source, target):
                if _EXCEL_DATE.match(gene):
                    flag(
                        "warning",
                        "date_like_identifier",
                        f"{gene!r} looks like a gene symbol converted to a date by a spreadsheet.",
                    )

        confidence = parse_number(record.confidence_score)
        if confidence is not None:
            scaled = confidence / confidence_scale
            if not 0 <= scaled <= 1:
                too_large += scaled > 1
                if status == "valid":
                    status = "invalid_confidence"
                flag(
                    "error",
                    "invalid_confidence",
                    f"Confidence {record.confidence_score!r} is not within 0-{confidence_scale:g}.",
                )
                confidence = None
            else:
                confidence = scaled

        weight = parse_number(record.weight)
        if weight is not None and math.isnan(weight):
            if status == "valid":
                status = "invalid_weight"
            flag("error", "invalid_weight", f"Weight {record.weight!r} is not a finite number.")
            weight = None

        direction = None
        if not is_missing(record.direction):
            direction = _DIRECTIONS.get(str(record.direction).strip().lower())
            if direction is None:
                if status == "valid":
                    status = "invalid_direction"
                flag("error", "invalid_direction", f"Unknown direction {record.direction!r}.")

        if status == "valid" and source == target:
            flag("info", "self_loop", f"{source} interacts with itself.")
        sign = interaction_sign(record.interaction_type)
        if weight is not None and weight < 0:
            if sign == 1:
                flag("warning", "sign_mismatch", "Activating type with a negative weight.")
            sign = -1
        evidence = classify_evidence(record.evidence_class, record.evidence_source, record.interaction_type)
        if evidence == "correlation" and sign == 0 and weight is not None and weight > 0:
            sign = 1
        for key, value in (
            ("source_gene", source), ("target_gene", target), ("confidence_score", confidence),
            ("weight", weight), ("direction", direction), ("sign", sign), ("evidence_class", evidence),
        ):  # fmt: skip
            typed[key].append(value)
        statuses.append(status)

    for key, values in typed.items():
        dtype: Any = float if key in {"confidence_score", "weight"} else object
        frame[key] = pd.Series(values, index=frame.index, dtype=dtype)
    frame["status"] = pd.Series(statuses, index=frame.index, dtype=object)
    if too_large and confidence_scale == 1:
        issues.append(
            Issue(
                "warning",
                "confidence_scale",
                f"{too_large} confidence values exceed 1. If scores run from 0 to 1000 "
                "(for example STRING), set the confidence scale to 1000.",
            )
        )
    issues.extend(_table_issues(frame))
    return ValidatedInteractions(frame, issues, list(table.malformed))


def _table_issues(frame: pd.DataFrame) -> list[Issue]:
    """Checks that need more than one record: duplicates, case variants, gaps."""
    issues: list[Issue] = []
    valid = frame[frame["status"] == "valid"]
    seen: dict[tuple[str, str], int] = {}
    genes: dict[str, set[str]] = {}
    for rid, line, source, target in zip(
        valid["record_id"], valid["line"], valid["source_gene"], valid["target_gene"], strict=True
    ):
        for gene in (source, target):
            genes.setdefault(gene.casefold(), set()).add(gene)
        pair = (min(source, target), max(source, target))
        if pair in seen:
            issues.append(
                Issue(
                    "warning",
                    "duplicate_interaction",
                    f"{source} - {target} repeats the gene pair of record {seen[pair]}.",
                    line=None if is_missing(line) else int(line),
                    record_id=int(rid),
                )
            )
        else:
            seen[pair] = int(rid)
    for variants in genes.values():
        if len(variants) > 1:
            issues.append(
                Issue(
                    "warning",
                    "case_variant",
                    f"Identifiers differ only in case and stay separate nodes: "
                    f"{', '.join(sorted(variants))}.",
                )
            )
    for column in ("confidence_score", "weight", "evidence_source", "interaction_type"):
        missing = int(valid[column].isna().sum())
        if 0 < missing < len(valid):
            issues.append(
                Issue(
                    "warning",
                    "missing_values",
                    f"{column} is missing in {missing} of {len(valid)} valid records.",
                )
            )
    return issues
