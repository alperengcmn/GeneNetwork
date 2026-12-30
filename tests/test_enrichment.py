from math import comb

import numpy as np
import pytest

from genenetwork.enrichment import (
    AnnotationSet,
    enrichment_analysis,
    hypergeometric_pvalue,
    read_annotations,
    read_enrichment_results,
)
from genenetwork.utils import AnalysisError, ConfigError, InputError

GENES = [f"G{i:02d}" for i in range(20)]


def sets(**terms):
    return AnnotationSet({k: (k, "test", frozenset(v)) for k, v in terms.items()}, source="test", version="1")


def test_pvalue_from_binomial_coefficients():
    # At least 3 of 4 drawn genes carry a term held by 5 of 20.
    expected = (comb(5, 3) * comb(15, 1) + comb(5, 4)) / comb(20, 4)
    assert hypergeometric_pvalue(3, 4, 5, 20) == pytest.approx(expected)
    assert hypergeometric_pvalue(0, 4, 5, 20) == 1


def test_analysis_by_hand():
    annotations = sets(T1=GENES[:5], T2=GENES)
    result = enrichment_analysis({"q": [*GENES[:3], "G10"]}, annotations, GENES)
    row = result.table.set_index("term_id").loc["T1"]
    assert (row["overlap"], row["query_size"], row["term_size"], row["background_size"]) == (3, 4, 5, 20)
    assert row["enrichment_ratio"] == pytest.approx((3 / 4) / (5 / 20))
    assert row["overlap_genes"] == "G00;G01;G02"
    assert row["p_adjusted"] == pytest.approx(min(1, 2 * row["p_value"]))
    assert result.table.set_index("term_id").loc["T2", "p_value"] == 1


def test_background_restricts_everything():
    annotations = sets(T1=GENES[:5], T2=GENES[:10])
    result = enrichment_analysis({"q": [*GENES[:3], "OUT"]}, annotations, GENES)
    assert result.parameters["background_annotated"] == 10
    text = " ".join(result.notes)
    assert "10 of 20 background genes" in text
    assert "1 genes are not in the background" in text


def test_correction_scope():
    annotations = sets(T1=GENES[:5], T2=GENES[5:12], T3=GENES)
    queries = {"a": GENES[:4], "b": GENES[8:14], "none": ["OUT"]}
    both = enrichment_analysis(queries, annotations, GENES)
    each = enrichment_analysis(queries, annotations, GENES, scope="query")
    assert len(both.table) == 6
    best = both.table.iloc[0]
    assert best["term_id"] == "T1"
    assert best["p_adjusted"] == pytest.approx(6 * best["p_value"])
    assert each.table.iloc[0]["p_adjusted"] == pytest.approx(3 * best["p_value"])
    assert "not tested" in " ".join(both.notes)


def test_null_queries_are_rarely_significant():
    rng = np.random.default_rng(0)
    genes = [f"X{i}" for i in range(300)]
    annotations = sets(**{f"T{i}": rng.choice(genes, 20, replace=False) for i in range(50)})
    queries = {f"q{i}": rng.choice(genes, 25, replace=False) for i in range(10)}
    assert len(enrichment_analysis(queries, annotations, genes).significant) <= 1


def test_argument_errors():
    annotations = sets(T1=GENES[:5])
    for options in (
        {"correction": "x"},
        {"scope": "x"},
        {"alpha": 0},
        {"min_term_size": 9, "max_term_size": 3},
    ):
        with pytest.raises(ConfigError):
            enrichment_analysis({"q": GENES}, annotations, GENES, **options)
    with pytest.raises(AnalysisError, match="No background gene"):
        enrichment_analysis({"q": GENES}, annotations, ["x"])
    with pytest.raises(AnalysisError, match="size limits"):
        enrichment_analysis({"q": GENES}, annotations, GENES, min_term_size=10)


def test_read_gmt_and_table(write):
    gmt = read_annotations(write("a.gmt", "T1\tfirst\tA\tB\n\nT2\t\tC\n"), source="demo")
    assert gmt.terms["T1"] == ("first", "demo", frozenset("AB"))
    assert gmt.terms["T2"][0] == "T2"
    table = read_annotations(
        write("a.tsv", "term_id\tterm_name\tcategory\tgene\nT1\tfirst\tBP\tA\nT1\tfirst\tBP\tB\n")
    )
    assert table.terms["T1"] == ("first", "BP", frozenset("AB"))
    assert table.provenance()["annotated_genes"] == 2
    result = enrichment_analysis({"q": ["A"]}, table, "AB", min_term_size=1)
    assert "version or retrieval date was not provided" in " ".join(result.notes)


@pytest.mark.parametrize(
    ("name", "text"),
    [
        ("a.gmt", "T1\tx\n"), ("a.gmt", "T1\tx\tA\nT1\tx\tB\n"), ("a.gmt", "\n"),
        ("a.tsv", "x\ty\n1\t2\n"), ("a.tsv", "term_id\tgene\nT1\t\n"), ("a.tsv", "term_id\tgene\nT1\n"),
        ("a.json", "{}"),
    ],
)  # fmt: skip
def test_bad_annotations(write, name, text):
    with pytest.raises(InputError):
        read_annotations(write(name, text))


def test_import_gprofiler_export(write):
    text = (
        "source,term_name,term_id,highlighted,adjusted_p_value,negative_log10_of_adjusted_p_value,"
        "term_size,query_size,intersection_size,effective_domain_size,intersections\n"
        'GO:BP,demo,GO:X,true,0.01,2,10,5,4,100,"A,B,C,D"\n'
    )
    result = read_enrichment_results(write("g.csv", text))
    row = result.table.iloc[0]
    assert row["enrichment_ratio"] == pytest.approx(8)
    assert np.isnan(row["p_value"])
    assert row["overlap_genes"] == "A;B;C;D"
    assert row["significant"]


def test_import_enrichr_export(write):
    text = "Term\tOverlap\tP-value\tAdjusted P-value\tGenes\ndemo\t3/40\t0.001\t0.2\tA;B;C\n"
    result = read_enrichment_results(write("e.txt", text))
    row = result.table.iloc[0]
    assert (row["overlap"], row["term_size"]) == (3, 40)
    assert not row["significant"]


@pytest.mark.parametrize(
    "text",
    ["a\tb\n1\t2\n", "a\tb\n1\n", "Term\tOverlap\tP-value\tAdjusted P-value\tGenes\nd\t3/40\tx\t0.2\tA\n"],
)
def test_unrecognised_exports(write, text):
    with pytest.raises(InputError):
        read_enrichment_results(write("e.txt", text))
