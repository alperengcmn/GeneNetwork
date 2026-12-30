"""Correlations and corrections are compared with SciPy pair by pair."""

import numpy as np
import pandas as pd
import pytest
from scipy import stats

from genenetwork.coexpression import (
    CoexpressionConfig,
    adjust_pvalues,
    coexpression_analysis,
    coexpression_network,
    correlate,
    partial_correlation,
)
from genenetwork.parser import ExpressionMatrix
from genenetwork.utils import AnalysisError, ConfigError


def matrix(values, names=None):
    values = np.asarray(values, dtype=float)
    names = names or [f"G{i}" for i in range(len(values))]
    return ExpressionMatrix(
        pd.DataFrame(values, index=names, columns=[f"S{i}" for i in range(values.shape[1])])
    )


@pytest.fixture
def random_values():
    rng = np.random.default_rng(3)
    base = rng.normal(size=(8, 25))
    base[1] += 1.5 * base[0]
    base[2] -= 2 * base[0]
    return base


@pytest.mark.parametrize("method", ["pearson", "spearman"])
@pytest.mark.parametrize("missing", [False, True])
def test_matches_scipy(random_values, method, missing):
    values = random_values
    if missing:
        values[0, :3] = np.nan
        values[4, 2:6] = np.nan
    config = CoexpressionConfig(method=method, threshold=0, alpha=1, correction="none")
    result = coexpression_analysis(matrix(values), config)
    assert result.pairs_tested == 28
    function = stats.pearsonr if method == "pearson" else stats.spearmanr
    for row in result.significant.itertuples():
        x, y = values[int(row.gene_a[1])], values[int(row.gene_b[1])]
        shared = ~np.isnan(x) & ~np.isnan(y)
        r, p = function(x[shared], y[shared])
        assert row.correlation == pytest.approx(r, abs=1e-12)
        assert row.p_value == pytest.approx(p, rel=1e-8)
        assert row.samples == shared.sum()


def test_spearman_with_ties():
    values = [[1, 1, 2, 2, 3, 4], [2, 1, 1, 4, 4, 5]]
    r, _ = correlate(np.array(values, dtype=float), True, 5)
    assert r[0, 1] == pytest.approx(stats.spearmanr(*values).statistic)


@pytest.mark.parametrize("method", ["bh", "by"])
def test_fdr_matches_scipy(method):
    p = np.random.default_rng(1).uniform(size=200) ** 3
    np.testing.assert_allclose(adjust_pvalues(p, method), stats.false_discovery_control(p, method=method))


def test_corrections_by_hand():
    p = np.array([0.01, 0.04, 0.03, 0.5])
    np.testing.assert_allclose(adjust_pvalues(p, "bonferroni"), [0.04, 0.16, 0.12, 1])
    np.testing.assert_allclose(adjust_pvalues(p, "holm"), [0.04, 0.09, 0.09, 0.5])
    np.testing.assert_allclose(adjust_pvalues(p, "bh"), [0.04, 0.16 / 3, 0.16 / 3, 0.5])
    np.testing.assert_allclose(adjust_pvalues(p, "none"), p)
    assert adjust_pvalues(np.array([])).size == 0


def test_correction_errors():
    with pytest.raises(ConfigError):
        adjust_pvalues(np.array([0.1]), "x")
    with pytest.raises(AnalysisError):
        adjust_pvalues(np.array([1.1]))
    with pytest.raises(AnalysisError):
        adjust_pvalues(np.array([np.nan]))


def test_correction_covers_all_pairs_not_only_strong_ones(random_values):
    strict = coexpression_analysis(matrix(random_values), CoexpressionConfig(threshold=0.7))
    row = strict.significant.iloc[-1]
    everything = coexpression_analysis(matrix(random_values), CoexpressionConfig(threshold=0, alpha=1))
    same = everything.significant.query("gene_a == @row.gene_a and gene_b == @row.gene_b")
    assert same["q_value"].iloc[0] == row["q_value"]


def test_false_discoveries_are_rare_in_noise():
    noise = np.random.default_rng(11).normal(size=(80, 20))
    result = coexpression_analysis(matrix(noise), CoexpressionConfig(threshold=0))
    assert len(result.significant) <= 2


def test_constant_and_sparse_genes_are_excluded_with_reason(random_values):
    values = np.vstack([random_values, np.full(25, 3.3), np.full(25, np.nan)])
    values[9, :4] = [1, 2, 3, 4]
    result = coexpression_analysis(matrix(values))
    assert result.excluded == {"G8": "constant expression", "G9": "fewer than 5 observed samples"}


def test_pairs_without_enough_shared_samples():
    values = np.random.default_rng(1).normal(size=(3, 12))
    values[0, :6] = np.nan
    values[1, 6:] = np.nan
    result = coexpression_analysis(matrix(values))
    assert result.pairs_untestable == 1
    assert result.pairs_tested == 2
    assert np.isnan(result.correlation.loc["G0", "G1"])


def test_missing_value_policies(random_values):
    random_values[0, 0] = np.nan
    data = matrix(random_values)
    assert coexpression_analysis(data, CoexpressionConfig(missing="drop_genes")).excluded == {
        "G0": "missing values"
    }
    with pytest.raises(AnalysisError, match="'error'"):
        coexpression_analysis(data, CoexpressionConfig(missing="error"))


def test_partial_correlation_removes_an_indirect_link():
    rng = np.random.default_rng(5)
    a = rng.normal(size=400)
    b = a + rng.normal(scale=0.5, size=400)
    c = b + rng.normal(scale=0.5, size=400)
    data = np.vstack([a, b, c])
    r_ab, r_bc, r_ac = np.corrcoef(data)[[0, 1, 0], [1, 2, 2]]
    expected = (r_ac - r_ab * r_bc) / np.sqrt((1 - r_ab**2) * (1 - r_bc**2))
    assert partial_correlation(data)[0, 2] == pytest.approx(expected)
    config = CoexpressionConfig(method="partial", threshold=0.3)
    found = coexpression_analysis(matrix(data), config).significant
    assert {(x, y) for x, y in zip(found["gene_a"], found["gene_b"], strict=True)} == {
        ("G0", "G1"),
        ("G1", "G2"),
    }


def test_partial_correlation_limits():
    rng = np.random.default_rng(5)
    with pytest.raises(AnalysisError, match="samples"):
        partial_correlation(rng.normal(size=(10, 11)))
    x = rng.normal(size=(2, 30))
    with pytest.raises(AnalysisError, match="linear combinations"):
        partial_correlation(np.vstack([x, x.sum(axis=0)]))


def test_perfect_correlation_has_p_value_zero_and_stays_finite():
    x = np.arange(10.0)
    result = coexpression_analysis(matrix([x, 2 * x + 1, -x]))
    assert list(result.significant["correlation"].round(12)) == [1, -1, -1]
    assert result.significant["p_value"].max() < 1e-12


@pytest.mark.parametrize(("sign", "count"), [("both", 3), ("positive", 1), ("negative", 2)])
def test_sign_filter(sign, count):
    x = np.arange(10.0)
    result = coexpression_analysis(matrix([x, x**1.1, -x]), CoexpressionConfig(sign=sign))
    assert len(result.significant) == count


def test_size_limits(random_values):
    data = matrix(random_values)
    with pytest.raises(AnalysisError, match="max_genes"):
        coexpression_analysis(data, CoexpressionConfig(max_genes=5))
    top = coexpression_analysis(data, CoexpressionConfig(top_variable=3))
    assert len(top.genes) == 3
    assert "most variable" in " ".join(top.notes)
    with pytest.raises(AnalysisError, match="too few"):
        coexpression_analysis(matrix(random_values[:, :4]))
    with pytest.raises(AnalysisError, match="Fewer than two"):
        coexpression_analysis(matrix(random_values[:1]))
    small = coexpression_analysis(matrix(random_values[:, :8]), CoexpressionConfig(method="spearman"))
    assert "exploratory" in " ".join(small.notes)
    assert "approximation" in " ".join(small.notes)


def test_network_is_labelled_as_correlation(random_values):
    network = coexpression_network(coexpression_analysis(matrix(random_values)))
    assert network.kind == "coexpression"
    assert not network.directed
    assert len(network.graph) == 8
    data = network.graph.edges["G0", "G2"]
    assert data["evidence_class"] == "correlation"
    assert data["sign"] == -1
    assert data["weight"] > 0
    assert isinstance(data["p_value"], float)


@pytest.mark.parametrize(
    "options",
    [{"method": "x"}, {"threshold": 2}, {"alpha": 0}, {"min_samples": 2}, {"top_variable": 1}],
)
def test_invalid_config(options):
    with pytest.raises(ConfigError):
        CoexpressionConfig(**options).validate()
