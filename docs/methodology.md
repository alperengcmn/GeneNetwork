# Methodology

## From file to network

1. **Parse.** Values stay text. Lines with a wrong number of fields are set aside with their line number.
2. **Validate.** Identifiers, scores, weights and directions are checked. A record that fails keeps its reason.
3. **Filter.** Interaction type, evidence class and confidence act on single records, before merging.
4. **Group.** Records are grouped by gene pair. Order matters only in directed networks.
5. **Score.** One evidence class is primary for each edge. Scores are aggregated inside it.
6. **Audit.** `record_audit.tsv` lists every input line with what happened to it.

## Evidence classes

| Class | Meaning | Rank |
| --- | --- | --- |
| `experimental` | Measured in an assay | 1 |
| `database` | Curated or integrated by a database | 2 |
| `predicted` | Computational prediction, homology or text mining | 3 |
| `unspecified` | No recognisable evidence | 4 |
| `correlation` | Statistical association only | 5 |

An `evidence_class` column has priority. Without it, keywords in the evidence source and interaction type decide. A type such as "physical" does not set a class: it says what is claimed, not how it is supported.

## Several records for one edge

`evidence_policy` controls what happens when classes differ:

| Policy | Behaviour |
| --- | --- |
| `priority` (default) | Only records of the highest-ranked class give the score. Others are kept in `evidence_classes` and marked `used_secondary` |
| `combine` | All records are aggregated together. Use it only when their scores share a scale |
| `error` | The build stops |

`aggregation` combines scores inside the class: `max` (default), `mean`, `min`, `first` or `noisy_or`. Noisy-or, 1 - Π(1 - sᵢ), assumes independent evidence, which rarely holds when databases copy from each other.

## Weights

Edge weight is tie strength. It comes from the `weight` column if every used record has one, otherwise from the confidence score if that is complete, otherwise the network is unweighted. Two columns are never mixed. Negative weights are stored as a strength and a sign.

Path-based metrics need lengths, so strength is converted:

| Transform | Length | Requires |
| --- | --- | --- |
| `inverse` (default) | 1 / w | w > 0 |
| `one_minus` | 1 - w | 0 < w ≤ 1 |
| `neg_log` | -ln w | 0 < w ≤ 1 |

## Direction

A directed network accepts records without direction by rule: records marked undirected add both directions, records without a value are read as source to target and flagged `direction_assumed`. Set `undirected_records` to `exclude` or `error` for a stricter rule.

## Self-interactions and isolated genes

Homodimers and autoregulation stay in the network and its exports. All topology metrics leave them out, because a loop connects nothing and would inflate degree. Genes without edges stay in the network unless `isolated_nodes: remove` is set.

## Database files

| Source | Treatment |
| --- | --- |
| STRING | Class of the strongest channel; reversed copies of a line are counted once and reported |
| BioGRID TAB 3.0 | Class experimental; scores are kept as metadata, because they differ between studies |
| PSI-MITAB | Gene names if present, otherwise accessions; MI score as confidence; negative records never become edges |

## Enrichment

For background size N, term size K, query size n and overlap k:

P(X ≥ k) = Σᵢ₌ₖ C(K, i) C(N - K, n - i) / C(N, n)

The background is reduced to annotated genes. By default, one Benjamini-Hochberg correction covers all modules and terms together. The enrichment ratio is (k / n) / (K / N).

The default background of `analyze` is all genes in the network. If your genes were preselected, for example by differential expression, supply the genes that could have been selected instead.

## Comparison

Shared edges depend on shared genes. Edge Jaccard is therefore given for all edges and for edges among shared genes. Degree distributions are compared with the Kolmogorov-Smirnov and Wasserstein distances as descriptions. No p-value is given, because degrees in one network are not independent. Networks that differ in kind, direction or organism are refused unless you allow it.
