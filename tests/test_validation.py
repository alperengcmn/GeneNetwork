import math

import pytest

from genenetwork.utils import ConfigError
from genenetwork.validation import (
    classify_evidence,
    interaction_sign,
    parse_number,
    validate_interactions,
)


def codes(result):
    return [issue.code for issue in result.issues]


def test_status_of_every_problem(table):
    result = validate_interactions(
        table(
            "source\ttarget\tconfidence\tweight\tdirection\n"
            "A\tB\t0.5\t1\tdirected\n"
            "\tB\t0.5\t1\tdirected\n"
            "A\tC\t1.5\t1\tdirected\n"
            "A\tD\t0.5\tx\tdirected\n"
            "A\tE\t0.5\t1\tsideways\n"
            "A\tF\t-0.1\t1\t->\n"
            "A\tG\t0.5\tinf\t->\n"
        )
    )
    assert list(result.records["status"]) == [
        "valid", "missing_identifier", "invalid_confidence", "invalid_weight", "invalid_direction",
        "invalid_confidence", "invalid_weight",
    ]  # fmt: skip
    assert "confidence_scale" in codes(result)
    assert result.summary()["records"] == 7


def test_duplicates_ignore_order_and_self_loops_are_noted(table):
    result = validate_interactions(table("source\ttarget\nA\tB\nB\tA\nC\tC\n"))
    assert codes(result).count("duplicate_interaction") == 1
    assert "self_loop" in codes(result)
    assert (result.records["status"] == "valid").all()


def test_identifier_checks(table):
    result = validate_interactions(table("source\ttarget\n2-Mar\tTp53\nTP53\tA\x07\n  X  Y \tB\n"))
    assert {"date_like_identifier", "invalid_identifier"} <= set(codes(result))
    assert result.records["source_gene"][2] == "X Y"
    both = "source\ttarget\nTp53\tA\nTP53\tB\n"
    assert "case_variant" in codes(validate_interactions(table(both)))
    assert "case_variant" not in codes(validate_interactions(table(both), identifier_case="upper"))


def test_confidence_scale(table):
    result = validate_interactions(table("source\ttarget\tscore\nA\tB\t900\n"), confidence_scale=1000)
    assert result.records["confidence_score"][0] == pytest.approx(0.9)


def test_missing_values_are_counted(table):
    result = validate_interactions(table("source\ttarget\tscore\nA\tB\t0.9\nA\tC\tNA\n"))
    assert "missing_values" in codes(result)


@pytest.mark.parametrize(
    ("explicit", "source", "kind", "expected"),
    [
        ("experimental", "KEGG", None, "experimental"),
        ("experimentally determined", None, None, "experimental"),
        ("something", None, None, "unspecified"),
        (None, "Yeast two-hybrid", "physical", "experimental"),
        (None, "ChIP-seq", None, "experimental"),
        (None, "KEGG", None, "database"),
        (None, "BioGRID", None, "database"),
        (None, "text mining", None, "predicted"),
        (None, "KEGG", "co-expression", "correlation"),
        (None, "Pearson correlation", None, "correlation"),
        (None, None, "physical", "unspecified"),
        (None, None, None, "unspecified"),
    ],
)
def test_evidence_classes(explicit, source, kind, expected):
    assert classify_evidence(explicit, source, kind) == expected


@pytest.mark.parametrize(
    ("kind", "sign"),
    [("activation", 1), ("inhibits", -1), ("repression", -1), ("binding", 0), (None, 0),
     ("activation or repression", 0)],
)  # fmt: skip
def test_signs(kind, sign):
    assert interaction_sign(kind) == sign


def test_sign_from_weight(table):
    text = "source\ttarget\tinteraction_type\tweight\nA\tB\tactivation\t-0.5\nA\tC\tcoexpression\t0.5\n"
    result = validate_interactions(table(text))
    assert list(result.records["sign"]) == [-1, 1]
    assert "sign_mismatch" in codes(result)


def test_parse_number():
    assert parse_number("NA") is None
    assert parse_number("1e-3") == 0.001
    assert math.isnan(parse_number("x"))
    assert math.isnan(parse_number("inf"))


def test_invalid_options(table):
    parsed = table("source\ttarget\nA\tB\n")
    with pytest.raises(ConfigError):
        validate_interactions(parsed, confidence_scale=0)
    with pytest.raises(ConfigError):
        validate_interactions(parsed, identifier_case="lower")
