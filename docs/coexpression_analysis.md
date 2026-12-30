# Co-expression analysis

## Input

A normalised expression matrix. Raw counts are not suitable: library size alone creates correlations. Use, for example, log-transformed normalised values and correct known batch effects first. State the orientation with `--genes-as rows` or `--genes-as columns`; it is never guessed.

## Correlation

| Method | Measures | Needs |
| --- | --- | --- |
| `pearson` | Linear association | Roughly normal values, few outliers |
| `spearman` | Monotonic association | Ranks only |
| `partial` | Association after linear control for all other genes | Complete data and at least 3 more samples than genes |

p-values are two-sided and come from t = r √(df / (1 - r²)), with df = n - 2, or n - 2 - k for a partial correlation with k controlled genes. For Spearman this is an approximation.

## Selection

A pair becomes an edge if |r| ≥ `threshold` **and** the adjusted p-value ≤ `alpha`. The correction covers all tested pairs. Correcting only pairs above the threshold would be wrong, because they were selected by their size.

| Correction | Controls |
| --- | --- |
| `bh` (default) | False discovery rate, for independent or positively dependent tests |
| `by` | False discovery rate under any dependence; stricter |
| `holm`, `bonferroni` | Chance of any false positive |

## Difficult data

| Situation | Behaviour |
| --- | --- |
| Missing values | `pairwise` (default) uses the samples both genes have; `drop_genes` and `error` are alternatives |
| Constant gene | Excluded and listed; correlation is undefined |
| Fewer than `min_samples` (5) | Stops |
| Fewer than 15 samples | Runs with a warning |
| More than `max_genes` (5000) | Stops; use `--top-variable` |

With pairwise deletion, pairs can have different sample sizes. The `samples` column shows them.

## Interpretation

Correlation can come from direct regulation, a shared regulator, cell composition, batch effects or chance. It does not show physical binding, and it has no direction. In exports all edges have the evidence class `correlation`. A fixed threshold is a choice; repeat the analysis with others.

## References

- Benjamini Y, Hochberg Y (1995) *Journal of the Royal Statistical Society B* 57(1):289-300. [doi:10.1111/j.2517-6161.1995.tb02031.x](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)
- Benjamini Y, Yekutieli D (2001) *Annals of Statistics* 29(4):1165-1188. [doi:10.1214/aos/1013699998](https://doi.org/10.1214/aos/1013699998)
- Zhang B, Horvath S (2005) *Statistical Applications in Genetics and Molecular Biology* 4(1). [doi:10.2202/1544-6115.1128](https://doi.org/10.2202/1544-6115.1128)
