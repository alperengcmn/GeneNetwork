# Synthetic regulatory network

GeneNetwork 1.0.0 | 2026-01-01T00:00:00Z | seed 42

## Executive summary

- The directed network has 23 genes and 37 edges. All genes belong to one connected component.
- The average clustering coefficient is 0.328 and the density 0.071. Neighbours of a gene are connected more often than two random genes.
- The highest-ranked hub candidates are TFC, TFB, TFA, TFD, SYN002. This describes their position in this network. It is not evidence of biological importance, which needs independent data.
- Louvain found 4 modules with modularity 0.278. Across 10 runs the mean adjusted Rand index was 0.45, so the partition is unstable.
- In the simulations the robustness index was 0.403 for random and 0.148 for the most damaging targeted node removal. Connectivity depends more on a few central nodes than on typical ones.

## Data and methods

| Input | Format | Records | SHA-256 |
| --- | --- | ---: | --- |
| data/example_interactions/regulatory.tsv | tsv | 37 | 3a7939d719a997a48cf00d6e0898db6557cac110e713218107d027e25bcccf1c |

- Network type: regulatory, directed, unweighted
- Organism: synthetic
- Condition: not given

### Construction parameters

| Parameter | Value |
| --- | --- |
| Network type | auto |
| Network kind | regulatory |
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
| Resolved network type | directed |
| Weight column | not defined |

### What happened to each input record

| Outcome | Records |
| --- | --- |
| used | 37 |

### Data checks

| Severity | Check | Count | Example |
| --- | --- | ---: | --- |
| info | self loop | 1 | TFD interacts with itself. |

## Network statistics

| Statistic | Value |
| --- | --- |
| Genes | 23 |
| Edges | 37 |
| Self-interactions | 1 |
| Isolated genes | 0 |
| Density | 0.07115 |
| Average degree | 3.13 |
| Median degree | 2 |
| Maximum degree | 11 |
| Connected components | 1 |
| Genes in the largest component | 23 |
| Share in the largest component | 1 |
| Average clustering coefficient | 0.3276 |
| Transitivity | 0.1827 |
| Degree assortativity | -0.7547 |
| Strongly connected components | 21 |
| Genes in the largest strong component | 3 |
| Reciprocity | 0 |
| Acyclic | no |
| Diameter | 2 |
| Average shortest path length | 1.5 |
| Path scope | largest strongly connected component |

The network has 21 strongly connected components, so distances between them are infinite. Values describe only the largest one (3 of 23 nodes).

## Results

### Hub gene candidates

Criterion: top 10 by mean percentile of degree, betweenness, eigenvector; at least 2 neighbours. Each gene is a computational network candidate, not a proven key gene.

| Hub rank | Gene | Hub score | Degree | Betweenness | Eigenvector |
| ---: | --- | ---: | ---: | ---: | ---: |
| 1 | TFC | 0.9848 | 0.5 | 0.04329 | 0.5774 |
| 2 | TFB | 0.947 | 0.4545 | 0.03247 | 0.5774 |
| 3 | TFA | 0.9318 | 0.4545 | 0.02273 | 0.5774 |
| 4 | TFD | 0.5758 | 0.4091 | 0.0184 | not defined |
| 5 | SYN002 | 0.3939 | 0.1364 | 0 | not defined |
| 5 | SYN015 | 0.3939 | 0.1364 | 0 | not defined |
| 5 | SYN023 | 0.3939 | 0.1364 | 0 | not defined |
| 8 | SYN003 | 0.3182 | 0.09091 | 0 | not defined |
| 8 | SYN004 | 0.3182 | 0.09091 | 0 | not defined |
| 8 | SYN005 | 0.3182 | 0.09091 | 0 | not defined |
| 8 | SYN014 | 0.3182 | 0.09091 | 0 | not defined |
| 8 | SYN018 | 0.3182 | 0.09091 | 0 | not defined |
| 8 | SYN019 | 0.3182 | 0.09091 | 0 | not defined |
| 8 | SYN022 | 0.3182 | 0.09091 | 0 | not defined |

- 20 genes without eigenvector centrality scored 0.
- 14 genes are flagged because of ties at position 10.

### Centrality

| Gene | Degree | Betweenness | Closeness | Eigenvector | PageRank | Harmonic | k-core |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| TFC | 0.5 | 0.04329 | 0.06061 | 0.5774 | 0.0413 | 0.06818 | 3 |
| TFA | 0.4545 | 0.02273 | 0.06061 | 0.5774 | 0.04091 | 0.06818 | 3 |
| TFB | 0.4545 | 0.03247 | 0.06061 | 0.5774 | 0.04127 | 0.06818 | 3 |
| TFD | 0.4091 | 0.0184 | 0.06818 | not defined | 0.04091 | 0.08333 | 3 |
| SYN002 | 0.1364 | 0 | 0.1364 | not defined | 0.04867 | 0.1364 | 3 |
| SYN015 | 0.1364 | 0 | 0.1455 | not defined | 0.04912 | 0.1591 | 3 |
| SYN023 | 0.1364 | 0 | 0.1455 | not defined | 0.04951 | 0.1591 | 3 |
| SYN003 | 0.09091 | 0 | 0.1212 | not defined | 0.04565 | 0.1364 | 2 |
| SYN004 | 0.09091 | 0 | 0.1023 | not defined | 0.04516 | 0.1136 | 2 |
| SYN005 | 0.09091 | 0 | 0.1039 | not defined | 0.04526 | 0.1288 | 2 |
| SYN014 | 0.09091 | 0 | 0.1039 | not defined | 0.04526 | 0.1288 | 2 |
| SYN018 | 0.09091 | 0 | 0.1023 | not defined | 0.04478 | 0.1136 | 2 |
| SYN019 | 0.09091 | 0 | 0.1212 | not defined | 0.04565 | 0.1364 | 2 |
| SYN022 | 0.09091 | 0 | 0.1023 | not defined | 0.04481 | 0.1136 | 2 |
| SYN001 | 0.04545 | 0 | 0.07273 | not defined | 0.04175 | 0.0947 | 1 |
| SYN007 | 0.04545 | 0 | 0.06818 | not defined | 0.04091 | 0.08333 | 1 |
| SYN010 | 0.04545 | 0 | 0.06818 | not defined | 0.04091 | 0.08333 | 1 |
| SYN012 | 0.04545 | 0 | 0.06818 | not defined | 0.04127 | 0.08333 | 1 |
| SYN013 | 0.04545 | 0 | 0.06818 | not defined | 0.0413 | 0.08333 | 1 |
| SYN016 | 0.04545 | 0 | 0.07273 | not defined | 0.04175 | 0.0947 | 1 |
| SYN017 | 0.04545 | 0 | 0.06818 | not defined | 0.04127 | 0.08333 | 1 |
| SYN020 | 0.04545 | 0 | 0.06818 | not defined | 0.04127 | 0.08333 | 1 |
| SYN024 | 0.04545 | 0 | 0.06818 | not defined | 0.0413 | 0.08333 | 1 |

- Eigenvector centrality covers the largest strongly connected component (3 of 23 nodes); it is undefined elsewhere.

### Community summaries

Algorithm: louvain. Modularity: 0.2778.

| Module | Size | Internal edges | External edges | Internal density | External density | Conductance | Genes |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 1 | 6 | 5 | 8 | 0.3333 | 0.07843 | 0.4444 | SYN001, SYN005, SYN014, SYN016, SYN023, TFD |
| 2 | 6 | 5 | 8 | 0.3333 | 0.07843 | 0.4444 | SYN002, SYN012, SYN017, SYN018, SYN020, TFA |
| 3 | 6 | 5 | 8 | 0.3333 | 0.07843 | 0.4444 | SYN003, SYN004, SYN013, SYN019, SYN024, TFB |
| 4 | 5 | 4 | 10 | 0.4 | 0.1111 | 0.5556 | SYN007, SYN010, SYN015, SYN022, TFC |

- Edge direction was ignored for community detection.
- Negative edges were used by absolute strength, so a module can contain genes that change in opposite directions.

### Robustness (computational perturbation simulation)

| Strategy | Initial share in largest component | Robustness index | Share removed to halve it | Final share |
| --- | ---: | ---: | ---: | ---: |
| random nodes | 1 | 0.4026 | 0.3913 | 0 |
| degree | 1 | 0.1484 | 0.1304 | 0 |
| betweenness | 1 | 0.1484 | 0.1304 | 0 |
| random edges | 1 | 0.6065 | 0.6389 | 0.04348 |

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
- Modules are topological groups. Modularity has a resolution limit and can merge small groups; a module has no biological function until enrichment supports one.
- Robustness curves are computational perturbation simulations. They ignore dosage, compensation and dynamics and do not predict knockout phenotypes.

## Reproducibility

- Python 3.13.18, networkx 3.7, numpy 2.6.0, pandas 3.1.2, scipy 1.18.1, matplotlib 3.11.2, seaborn 0.13.2, jinja2 3.1.6, typer 0.31.0, PyYAML 6.0.5, igraph 1.0.0, plotly 7.3.0
```
genenetwork analyze --input data/example_interactions/regulatory.tsv --output results/regulatory --kind regulatory --organism synthetic --title 'Synthetic regulatory network' --config scripts/example.yaml
```

## References

1. Blondel VD et al. (2008) Fast unfolding of communities in large networks. Journal of Statistical Mechanics P10008. doi:10.1088/1742-5468/2008/10/P10008
2. Boldi P, Vigna S (2014) Axioms for centrality. Internet Mathematics 10(3-4):222-262. doi:10.1080/15427951.2013.865686
3. Borgatti SP (2006) Identifying sets of key players in a social network. Computational and Mathematical Organization Theory 12:21-34. doi:10.1007/s10588-006-7084-x
4. Brandes U (2001) A faster algorithm for betweenness centrality. Journal of Mathematical Sociology 25(2):163-177. doi:10.1080/0022250X.2001.9990249
5. Fortunato S, Barthélemy M (2007) Resolution limit in community detection. PNAS 104(1):36-41. doi:10.1073/pnas.0605965104
6. Hagberg AA, Schult DA, Swart PJ (2008) Exploring network structure, dynamics, and function using NetworkX. Proceedings of the 7th Python in Science Conference, 11-15. doi:10.25080/TCWV9851
7. Schneider CM et al. (2011) Mitigation of malicious attacks on networks. PNAS 108(10):3838-3841. doi:10.1073/pnas.1009440108
