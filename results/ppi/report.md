# Synthetic interaction network

GeneNetwork 1.0.0 | 2026-01-01T00:00:00Z | seed 42

## Executive summary

- The undirected network has 56 genes and 93 edges. All genes belong to one connected component.
- The average clustering coefficient is 0.245 and the density 0.060. Neighbours of a gene are connected more often than two random genes.
- The highest-ranked hub candidates are SYN001, SYN019, SYN034, SYN046, SYN004. This describes their position in this network. It is not evidence of biological importance, which needs independent data.
- Louvain found 5 modules with modularity 0.590. Across 10 runs the mean adjusted Rand index was 0.94, so the partition is stable.
- In the simulations the robustness index was 0.380 for random and 0.132 for the most damaging targeted node removal. Connectivity depends more on a few central nodes than on typical ones.
- control and treated share 61 edges (Jaccard 0.535) and 51 genes (Jaccard 0.911).
- 3 module-term pairs are significant after correction. They describe over-represented annotations, not proven module functions.

## Data and methods

| Input | Format | Records | SHA-256 |
| --- | --- | ---: | --- |
| data/example_interactions/control.tsv | tsv | 113 | 99a97bf5bee73042b057b1cf92c3b7f54a9da975c36bcf73697575df323f9e1b |

- Network type: gene interaction, undirected, weighted
- Organism: synthetic
- Condition: control

### Construction parameters

| Parameter | Value |
| --- | --- |
| Network type | undirected |
| Network kind | gene_interaction |
| Confidence | 0.4 |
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
| Weight column | confidence_score |

### What happened to each input record

| Outcome | Records |
| --- | --- |
| filtered low confidence | 1 |
| invalid confidence | 2 |
| missing identifier | 1 |
| not usable | 1 |
| used | 98 |
| used secondary | 11 |

### Data checks

| Severity | Check | Count | Example |
| --- | --- | ---: | --- |
| error | field count | 1 | Expected 7 fields, found 3. |
| error | invalid confidence | 2 | Confidence '1.700' is not within 0-1. |
| error | missing identifier | 1 | Source or target gene is missing. |
| warning | confidence scale | 1 | 1 confidence values exceed 1. If scores run from 0 to 1000 (for example STRING), set the confidence scale to 1000. |
| warning | duplicate interaction | 17 | SYN001 - SYN006 repeats the gene pair of record 5. |
| warning | mixed evidence | 1 | SYN001 - SYN002 has both correlation and other evidence; scored from database records only. |
| info | self loop | 1 | SYN001 interacts with itself. |

## Network statistics

| Statistic | Value |
| --- | --- |
| Genes | 56 |
| Edges | 93 |
| Self-interactions | 1 |
| Isolated genes | 0 |
| Density | 0.05974 |
| Average degree | 3.286 |
| Median degree | 3 |
| Maximum degree | 15 |
| Connected components | 1 |
| Genes in the largest component | 56 |
| Share in the largest component | 1 |
| Average clustering coefficient | 0.2449 |
| Transitivity | 0.1546 |
| Degree assortativity | -0.2146 |
| Diameter | 7 |
| Average shortest path length | 3.155 |
| Path scope | whole network |

## Results

### Hub gene candidates

Criterion: top 10 by mean percentile of degree, betweenness, eigenvector; at least 2 neighbours. Each gene is a computational network candidate, not a proven key gene.

| Hub rank | Gene | Hub score | Degree | Betweenness | Eigenvector |
| ---: | --- | ---: | ---: | ---: | ---: |
| 1 | SYN001 | 0.9939 | 0.2727 | 0.501 | 0.4614 |
| 2 | SYN019 | 0.9879 | 0.2364 | 0.503 | 0.4243 |
| 3 | SYN034 | 0.9606 | 0.1818 | 0.2943 | 0.216 |
| 4 | SYN046 | 0.9485 | 0.1818 | 0.2896 | 0.2117 |
| 5 | SYN004 | 0.9152 | 0.1091 | 0.06599 | 0.1783 |
| 6 | SYN011 | 0.8545 | 0.09091 | 0.05791 | 0.1473 |
| 7 | SYN018 | 0.8364 | 0.1091 | 0.01549 | 0.2111 |
| 8 | SYN022 | 0.7697 | 0.05455 | 0.04714 | 0.1614 |
| 9 | SYN026 | 0.7364 | 0.07273 | 0.006061 | 0.1695 |
| 10 | SYN017 | 0.7152 | 0.05455 | 0.03636 | 0.1327 |
| 10 | SYN027 | 0.7152 | 0.05455 | 0.03232 | 0.1393 |

- 11 genes are flagged because of ties at position 10.

### Centrality

| Gene | Degree | Betweenness | Closeness | Eigenvector | PageRank | Harmonic | k-core |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| SYN001 | 0.2727 | 0.501 | 0.3877 | 0.4614 | 0.06975 | 0.46 | 3 |
| SYN019 | 0.2364 | 0.503 | 0.3817 | 0.4243 | 0.06513 | 0.4548 | 2 |
| SYN034 | 0.1818 | 0.2943 | 0.3403 | 0.216 | 0.05161 | 0.4063 | 2 |
| SYN046 | 0.1818 | 0.2896 | 0.3473 | 0.2117 | 0.0636 | 0.4127 | 2 |
| SYN004 | 0.1091 | 0.06599 | 0.2626 | 0.1783 | 0.02779 | 0.3127 | 3 |
| SYN018 | 0.1091 | 0.01549 | 0.2661 | 0.2111 | 0.02801 | 0.3184 | 3 |
| SYN011 | 0.09091 | 0.05791 | 0.2782 | 0.1473 | 0.02295 | 0.3217 | 3 |
| SYN015 | 0.09091 | 0 | 0.2676 | 0.1652 | 0.02066 | 0.303 | 3 |
| SYN042 | 0.09091 | 0.03569 | 0.2433 | 0.06067 | 0.02171 | 0.2769 | 2 |
| SYN009 | 0.07273 | 0.008081 | 0.2271 | 0.1338 | 0.01824 | 0.2702 | 3 |
| SYN026 | 0.07273 | 0.006061 | 0.2738 | 0.1695 | 0.02185 | 0.318 | 2 |
| SYN030 | 0.07273 | 0.002694 | 0.2329 | 0.08287 | 0.01874 | 0.2634 | 2 |
| SYN031 | 0.07273 | 0.006061 | 0.1964 | 0.03562 | 0.02041 | 0.2284 | 2 |
| SYN037 | 0.07273 | 0.03636 | 0.2085 | 0.03514 | 0.0233 | 0.2493 | 2 |
| SYN002 | 0.05455 | 0.01818 | 0.2714 | 0.1215 | 0.01593 | 0.3006 | 2 |
| SYN003 | 0.05455 | 6.73e-04 | 0.2784 | 0.1634 | 0.01649 | 0.3184 | 3 |
| SYN008 | 0.05455 | 0 | 0.2549 | 0.1381 | 0.0154 | 0.2891 | 3 |
| SYN014 | 0.05455 | 0.004714 | 0.2063 | 0.07271 | 0.01751 | 0.2517 | 2 |
| SYN017 | 0.05455 | 0.03636 | 0.2751 | 0.1327 | 0.01671 | 0.3102 | 2 |
| SYN021 | 0.05455 | 0.01751 | 0.2837 | 0.1595 | 0.01631 | 0.3218 | 2 |
| SYN022 | 0.05455 | 0.04714 | 0.2808 | 0.1614 | 0.01656 | 0.3209 | 2 |
| SYN025 | 0.05455 | 0.01953 | 0.2756 | 0.1308 | 0.01668 | 0.3133 | 2 |
| SYN027 | 0.05455 | 0.03232 | 0.2821 | 0.1393 | 0.01649 | 0.3198 | 2 |
| SYN028 | 0.05455 | 0.033 | 0.2813 | 0.1292 | 0.01631 | 0.3182 | 2 |
| SYN032 | 0.05455 | 0.02963 | 0.249 | 0.08949 | 0.01654 | 0.2818 | 2 |

Showing 25 of 56 rows. Full table: `tables/centrality.tsv`.

### Community summaries

Algorithm: louvain. Modularity: 0.5895.

| Module | Size | Internal edges | External edges | Internal density | External density | Conductance | Genes |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 1 | 17 | 29 | 7 | 0.2132 | 0.01056 | 0.1077 | SYN001, SYN002, SYN003, SYN004, SYN005, SYN006, SYN008, SYN009, SYN010, SYN011, SYN012, SYN013 and 5 more |
| 2 | 13 | 18 | 7 | 0.2308 | 0.01252 | 0.1628 | SYN034, SYN035, SYN036, SYN037, SYN038, SYN039, SYN040, SYN042, SYN043, SYN044, SYN045, SYN051 and 1 more |
| 3 | 11 | 15 | 9 | 0.2727 | 0.01818 | 0.2308 | SYN019, SYN021, SYN022, SYN023, SYN024, SYN025, SYN026, SYN027, SYN028, SYN029, SYN033 |
| 4 | 10 | 9 | 4 | 0.2 | 0.008696 | 0.1818 | SYN007, SYN046, SYN047, SYN048, SYN049, SYN050, SYN052, SYN053, SYN054, SYN055 |
| 5 | 5 | 5 | 5 | 0.5 | 0.01961 | 0.3333 | SYN020, SYN030, SYN031, SYN032, SYN041 |

### Robustness (computational perturbation simulation)

| Strategy | Initial share in largest component | Robustness index | Share removed to halve it | Final share |
| --- | ---: | ---: | ---: | ---: |
| random nodes | 1 | 0.3804 | 0.3571 | 0 |
| degree | 1 | 0.1405 | 0.1429 | 0 |
| betweenness | 1 | 0.1315 | 0.1071 | 0 |
| random edges | 1 | 0.5614 | 0.5978 | 0.01786 |

- Results describe graph connectivity after simulated removal. They are not predictions of gene knockout phenotypes.

### Comparison: control and treated

| Quantity | Value |
| --- | --- |
| Genes in first | 56 |
| Genes in second | 51 |
| Shared genes | 51 |
| Genes only in first | 5 |
| Genes only in second | 0 |
| Gene Jaccard | 0.9107 |
| Edges in first | 92 |
| Edges in second | 83 |
| Shared edges | 61 |
| Edges only in first | 31 |
| Edges only in second | 22 |
| Edge Jaccard | 0.5351 |
| Edge Jaccard among shared genes | 0.5701 |
| Edge overlap coefficient | 0.7349 |
| Degree distribution KS distance | 0.1225 |
| Degree distribution Wasserstein distance | 0.5126 |
| Mean degree difference (second - first) | -0.03081 |
| Weight correlation on shared edges (Spearman) | -0.04485 |
| Shared edges with opposite sign | 0 |
| Degree rank correlation (Spearman) | 0.6526 |
| Betweenness rank correlation (Spearman) | 0.432 |
| PageRank rank correlation (Spearman) | 0.6276 |
| Community algorithm | louvain |
| Module agreement (ARI) | 0.2007 |
| Module agreement (NMI) | 0.351 |

Differences in definition: condition: control versus not given.

- Self-interactions are not compared (control: 1, treated: 0).
- Node sets differ. Edge Jaccard is given for all edges and for edges among the 51 shared genes; ranks and modules use shared genes only.

### Enrichment

Annotation: annotations.tsv, version simulated 1.0, retrieved not given, organism synthetic. Background: all genes in the network.

| Query | Category | Term | Name | Overlap | Term size | Enrichment ratio | p-value | Adjusted p | Overlap genes |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- |
| M1 | simulated | SIM:0001 | simulated process 1 | 13 | 16 | 2.533 | 1.17e-06 | 7.04e-05 | SYN001, SYN002, SYN003, SYN004, SYN005, SYN006, SYN008, SYN009, SYN010, SYN011, SYN012, SYN016 and 1 more |
| M2 | simulated | SIM:0003 | simulated process 3 | 8 | 11 | 3.212 | 7.16e-05 | 0.002149 | SYN035, SYN037, SYN038, SYN039, SYN040, SYN042, SYN044, SYN045 |
| M3 | simulated | SIM:0002 | simulated process 2 | 7 | 13 | 2.854 | 9.22e-04 | 0.01845 | SYN021, SYN022, SYN023, SYN025, SYN026, SYN028, SYN029 |

- 3 of 56 background genes have no annotation and were left out of the test.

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

### Robustness curves

![Robustness curves](figures/robustness.png)

Computational perturbation simulation with random and targeted removal.

### Network comparison

![Network comparison](figures/comparison.png)

Shared and unique genes and edges. J is the Jaccard index.

### Enriched terms

![Enriched terms](figures/enrichment.png)

Terms that pass the adjusted p-value threshold.

### Interactive network

[figures/network_interactive.html](figures/network_interactive.html)

## Interpretation

The statements in the executive summary describe network structure. Network association and centrality do not establish causality or biological importance.

## Limitations

- Edges are reported associations. Network position does not show causality, biological importance or essentiality.
- Interaction data are incomplete and biased towards well-studied genes, which raises the degree of those genes.
- Edges that rest on correlation: 1. Co-expression does not show physical binding, regulation or its direction, and can come from cell composition, batch effects or shared upstream causes.
- Edges that are computational predictions: 18.
- Modules are topological groups. Modularity has a resolution limit and can merge small groups; a module has no biological function until enrichment supports one.
- Robustness curves are computational perturbation simulations. They ignore dosage, compensation and dynamics and do not predict knockout phenotypes.
- Enrichment depends on the background, the annotation version and the module boundaries. Terms overlap, so significant terms are not independent findings.
- Differences between networks can come from coverage, thresholds or sample size as well as from biology.

## Reproducibility

- Python 3.13.18, networkx 3.7, numpy 2.6.0, pandas 3.1.2, scipy 1.18.1, matplotlib 3.11.2, seaborn 0.13.2, jinja2 3.1.6, typer 0.31.0, PyYAML 6.0.5, igraph 1.0.0, plotly 7.3.0
```
genenetwork analyze --input data/example_interactions/control.tsv --output results/ppi --network-type undirected --confidence 0.4 --metadata data/example_metadata/genes.tsv --annotations data/example_metadata/annotations.tsv --annotation-version 'simulated 1.0' --compare-with data/example_interactions/treated.tsv --organism synthetic --condition control --title 'Synthetic interaction network' --config scripts/example.yaml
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
