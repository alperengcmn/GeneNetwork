# Synthetic co-expression network

GeneNetwork 1.0.0 | 2026-01-01T00:00:00Z | seed 42

## Executive summary

- The undirected network has 50 genes and 163 edges. It has 14 connected components; the largest holds 20% of the genes.
- The average clustering coefficient is 0.758 and the density 0.133. Neighbours of a gene are connected more often than two random genes.
- The highest-ranked hub candidates are SYN005, SYN003, SYN006, SYN004, SYN001. This describes their position in this network. It is not evidence of biological importance, which needs independent data.
- Louvain found 14 modules with modularity 0.740. Across 10 runs the mean adjusted Rand index was 1.00, so the partition is stable.
- 163 of 1,225 tested gene pairs passed |r| ≥ 0.7 and adjusted p ≤ 0.05 (142 positive, 21 negative). These are statistical associations, not interactions.
- In the simulations the robustness index was 0.123 for random and 0.093 for the most damaging targeted node removal. Targeted removal was not clearly more damaging than random removal.

## Data and methods

| Input | Format | Records | SHA-256 |
| --- | --- | ---: | --- |
| data/example_expression/expression.tsv | expression | 163 | 686e8b8757817660ea70182709e9d49e33530f9b01e06b17e899f4c4bbc85fae |

- Network type: coexpression, undirected, weighted
- Organism: synthetic
- Condition: not given

### Construction parameters

| Parameter | Value |
| --- | --- |
| Network type | undirected |
| Network kind | coexpression |
| Confidence | 0 |
| Confidence scale | 1 |
| Missing confidence | exclude |
| Interaction types | no filter |
| Evidence classes | no filter |
| Identifier case | preserve |
| Aggregation | max |
| Evidence policy | priority |
| Weight source | auto |
| Distance transform | inverse |
| Self-interactions | keep |
| Isolated genes | keep |
| Undirected records | reciprocal |
| Resolved network type | undirected |
| Weight column | weight |

### What happened to each input record

| Outcome | Records |
| --- | --- |
| used | 163 |

## Network statistics

| Statistic | Value |
| --- | --- |
| Genes | 50 |
| Edges | 163 |
| Self-interactions | 0 |
| Isolated genes | 10 |
| Density | 0.1331 |
| Average degree | 6.52 |
| Median degree | 9 |
| Maximum degree | 9 |
| Connected components | 14 |
| Genes in the largest component | 10 |
| Share in the largest component | 0.2 |
| Average clustering coefficient | 0.758 |
| Transitivity | 0.9558 |
| Degree assortativity | 0.4487 |
| Diameter | 2 |
| Average shortest path length | 1.356 |
| Path scope | largest connected component |

The network has 14 connected components, so distances between them are infinite. Values describe only the largest one (10 of 50 nodes).

## Results

### Hub gene candidates

Criterion: top 10 by mean percentile of degree, betweenness, eigenvector; at least 2 neighbours. Each gene is a computational network candidate, not a proven key gene.

| Hub rank | Gene | Hub score | Degree | Betweenness | Eigenvector |
| ---: | --- | ---: | ---: | ---: | ---: |
| 1 | SYN005 | 0.8912 | 0.1837 | 0.001701 | 0.4196 |
| 2 | SYN003 | 0.7891 | 0.1633 | 0.008503 | 0.4013 |
| 3 | SYN006 | 0.7585 | 0.1429 | 0.002551 | 0.3724 |
| 4 | SYN004 | 0.7143 | 0.1224 | 8.50e-04 | 0.325 |
| 5 | SYN001 | 0.5748 | 0.1429 | 0 | 0.3507 |
| 6 | SYN009 | 0.5476 | 0.1224 | 0 | 0.3125 |
| 6 | SYN050 | 0.5476 | 0.1837 | 8.50e-04 | not defined |
| 8 | SYN010 | 0.5238 | 0.08163 | 0 | 0.2368 |
| 9 | SYN008 | 0.517 | 0.08163 | 0 | 0.2359 |
| 10 | SYN007 | 0.5102 | 0.08163 | 0 | 0.233 |

- 40 genes without eigenvector centrality scored 0.

### Centrality

| Gene | Degree | Betweenness | Closeness | Eigenvector | PageRank | Harmonic | k-core |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| SYN005 | 0.1837 | 0.001701 | 0.138 | 0.4196 | 0.03579 | 0.1381 | 4 |
| SYN019 | 0.1837 | 0 | 0.1504 | not defined | 0.02369 | 0.1507 | 9 |
| SYN020 | 0.1837 | 0 | 0.1457 | not defined | 0.02307 | 0.1461 | 9 |
| SYN021 | 0.1837 | 0 | 0.1541 | not defined | 0.02418 | 0.1543 | 9 |
| SYN022 | 0.1837 | 0 | 0.153 | not defined | 0.02404 | 0.1532 | 9 |
| SYN023 | 0.1837 | 0 | 0.1591 | not defined | 0.02486 | 0.1593 | 9 |
| SYN024 | 0.1837 | 0 | 0.158 | not defined | 0.0247 | 0.1581 | 9 |
| SYN025 | 0.1837 | 0 | 0.1518 | not defined | 0.02387 | 0.152 | 9 |
| SYN026 | 0.1837 | 0 | 0.1576 | not defined | 0.02464 | 0.1577 | 9 |
| SYN027 | 0.1837 | 0 | 0.1541 | not defined | 0.02419 | 0.1544 | 9 |
| SYN028 | 0.1837 | 0 | 0.1507 | not defined | 0.02372 | 0.1509 | 9 |
| SYN034 | 0.1837 | 0 | 0.1571 | not defined | 0.02471 | 0.1576 | 9 |
| SYN035 | 0.1837 | 0 | 0.1538 | not defined | 0.02423 | 0.154 | 9 |
| SYN036 | 0.1837 | 0 | 0.1484 | not defined | 0.02347 | 0.1484 | 9 |
| SYN037 | 0.1837 | 0 | 0.1456 | not defined | 0.02313 | 0.1459 | 9 |
| SYN038 | 0.1837 | 0 | 0.1561 | not defined | 0.02454 | 0.1564 | 9 |
| SYN039 | 0.1837 | 0 | 0.1571 | not defined | 0.0247 | 0.1575 | 9 |
| SYN040 | 0.1837 | 0 | 0.1486 | not defined | 0.02352 | 0.1488 | 9 |
| SYN041 | 0.1837 | 0 | 0.1511 | not defined | 0.02388 | 0.1515 | 9 |
| SYN042 | 0.1837 | 0 | 0.1546 | not defined | 0.02433 | 0.1548 | 9 |
| SYN043 | 0.1837 | 0 | 0.1555 | not defined | 0.02446 | 0.1557 | 9 |
| SYN046 | 0.1837 | 0 | 0.1503 | not defined | 0.02505 | 0.151 | 8 |
| SYN047 | 0.1837 | 0 | 0.1515 | not defined | 0.02516 | 0.1518 | 8 |
| SYN048 | 0.1837 | 0 | 0.1513 | not defined | 0.02518 | 0.1519 | 8 |
| SYN049 | 0.1837 | 0 | 0.141 | not defined | 0.02366 | 0.1413 | 8 |

Showing 25 of 50 rows. Full table: `tables/centrality.tsv`.

- Eigenvector centrality covers the largest component (10 of 50 nodes); it is undefined elsewhere. Several components share this size; the first by label was used.
- The network is disconnected. Closeness uses the Wasserman-Faust correction; harmonic centrality counts unreachable nodes as zero.

### Community summaries

Algorithm: louvain. Modularity: 0.7404.

| Module | Size | Internal edges | External edges | Internal density | External density | Conductance | Genes |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 1 | 10 | 29 | 0 | 0.6444 | 0 | 0 | SYN001, SYN002, SYN003, SYN004, SYN005, SYN006, SYN007, SYN008, SYN009, SYN010 |
| 2 | 10 | 45 | 0 | 1 | 0 | 0 | SYN019, SYN020, SYN021, SYN022, SYN023, SYN024, SYN025, SYN026, SYN027, SYN028 |
| 3 | 10 | 45 | 0 | 1 | 0 | 0 | SYN034, SYN035, SYN036, SYN037, SYN038, SYN039, SYN040, SYN041, SYN042, SYN043 |
| 4 | 10 | 44 | 0 | 0.9778 | 0 | 0 | SYN046, SYN047, SYN048, SYN049, SYN050, SYN051, SYN052, SYN053, SYN054, SYN055 |
| 5 | 1 | 0 | 0 | not defined | 0 | not defined | NOISE01 |
| 6 | 1 | 0 | 0 | not defined | 0 | not defined | NOISE02 |
| 7 | 1 | 0 | 0 | not defined | 0 | not defined | NOISE03 |
| 8 | 1 | 0 | 0 | not defined | 0 | not defined | NOISE04 |
| 9 | 1 | 0 | 0 | not defined | 0 | not defined | NOISE05 |
| 10 | 1 | 0 | 0 | not defined | 0 | not defined | NOISE06 |
| 11 | 1 | 0 | 0 | not defined | 0 | not defined | NOISE07 |
| 12 | 1 | 0 | 0 | not defined | 0 | not defined | NOISE08 |
| 13 | 1 | 0 | 0 | not defined | 0 | not defined | NOISE09 |
| 14 | 1 | 0 | 0 | not defined | 0 | not defined | NOISE10 |

- Negative edges were used by absolute strength, so a module can contain genes that change in opposite directions.

### Co-expression

| Quantity | Value |
| --- | --- |
| Method | pearson |
| Genes used | 50 |
| Genes excluded | 1 |
| Samples | 32 |
| Pairs tested | 1,225 |
| Pairs untestable | 0 |
| Threshold | 0.7 |
| Alpha | 0.05 |
| Correction | bh |
| Significant associations | 163 |
| Positive associations | 142 |
| Negative associations | 21 |

| Gene A | Gene B | Correlation | p-value | Adjusted p | Samples |
| --- | --- | ---: | ---: | ---: | ---: |
| SYN034 | SYN038 | 0.9053 | 1.11e-12 | 4.29e-10 | 32 |
| SYN034 | SYN039 | 0.9075 | 7.92e-13 | 4.29e-10 | 32 |
| SYN034 | SYN043 | 0.9037 | 1.40e-12 | 4.29e-10 | 32 |
| SYN039 | SYN042 | 0.9058 | 1.02e-12 | 4.29e-10 | 32 |
| SYN023 | SYN024 | 0.8997 | 2.54e-12 | 5.18e-10 | 32 |
| SYN024 | SYN026 | -0.8999 | 2.46e-12 | 5.18e-10 | 32 |
| SYN022 | SYN023 | 0.8973 | 3.53e-12 | 6.18e-10 | 32 |
| SYN026 | SYN027 | 0.8874 | 1.31e-11 | 2.01e-09 | 32 |
| SYN046 | SYN048 | 0.8856 | 1.65e-11 | 2.25e-09 | 32 |
| SYN038 | SYN041 | 0.8832 | 2.21e-11 | 2.70e-09 | 32 |
| SYN021 | SYN023 | 0.8786 | 3.84e-11 | 3.52e-09 | 32 |
| SYN023 | SYN027 | -0.8777 | 4.25e-11 | 3.52e-09 | 32 |
| SYN024 | SYN028 | -0.8789 | 3.70e-11 | 3.52e-09 | 32 |
| SYN034 | SYN042 | 0.8796 | 3.39e-11 | 3.52e-09 | 32 |
| SYN035 | SYN039 | 0.8765 | 4.88e-11 | 3.52e-09 | 32 |
| SYN039 | SYN043 | 0.8767 | 4.77e-11 | 3.52e-09 | 32 |
| SYN046 | SYN055 | 0.8774 | 4.41e-11 | 3.52e-09 | 32 |
| SYN048 | SYN052 | 0.8741 | 6.39e-11 | 4.12e-09 | 32 |
| SYN050 | SYN055 | 0.8744 | 6.20e-11 | 4.12e-09 | 32 |
| SYN046 | SYN050 | 0.873 | 7.21e-11 | 4.41e-09 | 32 |
| SYN021 | SYN026 | -0.8716 | 8.47e-11 | 4.94e-09 | 32 |
| SYN021 | SYN027 | -0.8704 | 9.64e-11 | 5.33e-09 | 32 |
| SYN034 | SYN041 | 0.8701 | 1.00e-10 | 5.33e-09 | 32 |
| SYN037 | SYN039 | 0.8695 | 1.06e-10 | 5.40e-09 | 32 |
| SYN047 | SYN055 | 0.8686 | 1.16e-10 | 5.71e-09 | 32 |

Showing 25 of 163 rows. Full table: `tables/coexpression.tsv`.

### Robustness (computational perturbation simulation)

| Strategy | Initial share in largest component | Robustness index | Share removed to halve it | Final share |
| --- | ---: | ---: | ---: | ---: |
| random nodes | 0.2 | 0.1228 | 0.66 | 0 |
| degree | 0.2 | 0.093 | 0.4 | 0 |
| betweenness | 0.2 | 0.173 | 0.86 | 0 |
| random edges | 0.2 | 0.1827 | 0.9509 | 0.02 |

- Results describe graph connectivity after simulated removal. They are not predictions of gene knockout phenotypes.

## Figures

### Interaction network

![Interaction network](figures/network.png)

Node size follows degree and edge width follows weight.

### Interaction evidence

![Interaction evidence](figures/evidence.png)

Edge style shows the primary evidence class of each edge.

### Degree distribution

![Degree distribution](figures/degree_distribution.png)

Observed degrees. No power law was fitted or assumed.

### Centrality comparison

![Centrality comparison](figures/centrality.png)

Agreement between centrality metrics and profile of the leading genes. Grey: undefined.

### Hub candidates

![Hub candidates](figures/hubs.png)

Hub candidates with their direct neighbours.

### Network modules

![Network modules](figures/communities.png)

Modules by topology only; no function is implied.

### Modularity

![Modularity](figures/modularity.png)

Edges ordered by module and the contribution of each module to modularity.

### Co-expression heatmap

![Co-expression heatmap](figures/coexpression_heatmap.png)

Pairwise correlations, ordered by average-linkage clustering.

### Correlation distribution

![Correlation distribution](figures/correlation_distribution.png)

All tested pairs and the pairs kept in the network.

### Robustness curves

![Robustness curves](figures/robustness.png)

Computational perturbation simulation with random and targeted removal.

### Interactive network

[figures/network_interactive.html](figures/network_interactive.html)

## Not included

- enrichment: No annotation file was given.

## Interpretation

The statements in the executive summary describe network structure. Network association and centrality do not establish causality or biological importance.

## Limitations

- Edges are reported associations. Network position does not show causality, biological importance or essentiality.
- Interaction data are incomplete and biased towards well-studied genes, which raises the degree of those genes.
- Edges that rest on correlation: 163. Co-expression does not show physical binding, regulation or its direction, and can come from cell composition, batch effects or shared upstream causes.
- Modules are topological groups. Modularity has a resolution limit and can merge small groups; a module has no biological function until enrichment supports one.
- Robustness curves are computational perturbation simulations. They ignore dosage, compensation and dynamics and do not predict knockout phenotypes.

## Reproducibility

- Python 3.13.18, networkx 3.7, numpy 2.6.0, pandas 3.1.2, scipy 1.18.1, matplotlib 3.11.2, seaborn 0.13.2, jinja2 3.1.6, typer 0.31.0, PyYAML 6.0.5, igraph 1.0.0, plotly 7.3.0
```
genenetwork analyze --expression data/example_expression/expression.tsv --output results/coexpression --threshold 0.7 --organism synthetic --title 'Synthetic co-expression network' --config scripts/example.yaml
```

## References

1. Benjamini Y, Hochberg Y (1995) Controlling the false discovery rate. Journal of the Royal Statistical Society B 57(1):289-300. doi:10.1111/j.2517-6161.1995.tb02031.x
2. Blondel VD et al. (2008) Fast unfolding of communities in large networks. Journal of Statistical Mechanics P10008. doi:10.1088/1742-5468/2008/10/P10008
3. Boldi P, Vigna S (2014) Axioms for centrality. Internet Mathematics 10(3-4):222-262. doi:10.1080/15427951.2013.865686
4. Borgatti SP (2006) Identifying sets of key players in a social network. Computational and Mathematical Organization Theory 12:21-34. doi:10.1007/s10588-006-7084-x
5. Brandes U (2001) A faster algorithm for betweenness centrality. Journal of Mathematical Sociology 25(2):163-177. doi:10.1080/0022250X.2001.9990249
6. Fortunato S, Barthélemy M (2007) Resolution limit in community detection. PNAS 104(1):36-41. doi:10.1073/pnas.0605965104
7. Hagberg AA, Schult DA, Swart PJ (2008) Exploring network structure, dynamics, and function using NetworkX. Proceedings of the 7th Python in Science Conference, 11-15. doi:10.25080/TCWV9851
8. Schneider CM et al. (2011) Mitigation of malicious attacks on networks. PNAS 108(10):3838-3841. doi:10.1073/pnas.1009440108
