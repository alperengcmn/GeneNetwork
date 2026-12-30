# Network metrics

n is the number of genes and m the number of edges. Self-interactions are left out. A is the adjacency matrix, w the edge strength and d the shortest path length.

## Network level

| Metric | Definition | Notes |
| --- | --- | --- |
| Density | 2m / (n(n - 1)); directed: m / (n(n - 1)) | |
| Average degree | Mean number of edges per gene | Directed: in plus out |
| Clustering of a gene | 2T / (k(k - 1)), T triangles, k neighbours | 0 if k < 2; undirected projection |
| Transitivity | 3 × triangles / connected triples | Undirected projection |
| Assortativity | Pearson correlation of the degrees at both ends of an edge | Undefined if all degrees are equal |
| Diameter | Longest shortest path, in steps | Largest component only |
| Average path length | Mean shortest path, in steps | Largest component only |

In a disconnected network the distance between components is infinite. The report therefore names the component to which diameter and path length apply. In directed networks this is the largest strongly connected component. Components above `path_limit` genes (default 5000) are skipped with a note.

## Gene level

| Metric | Definition | Weight used as |
| --- | --- | --- |
| Degree | k / (n - 1) | not used |
| Betweenness | Σ σ(s,t｜v) / σ(s,t), divided by the number of pairs | length |
| Closeness | (r / (n - 1)) · (r / Σ d), r reachable genes | length |
| Harmonic | Σ 1/d / (n - 1); unreachable genes add 0 | length |
| Eigenvector | Leading eigenvector: λx = Aᵀx, unit length | strength |
| PageRank | p = (1 - α)/n + α Σ p(u) w(u,v) / Σ w(u,·), α = 0.85 | strength |
| k-core | Largest k for which the gene is in a subgraph with minimum degree k | not used |

- σ(s,t) is the number of shortest paths from s to t, and σ(s,t｜v) those through v.
- Closeness has the Wasserman-Faust factor r / (n - 1), so genes in small components do not look central.
- In directed networks, closeness, harmonic and eigenvector centrality follow **incoming** paths. A regulator without regulators has the value 0 there; use out-degree or betweenness for it.
- Eigenvector centrality is not unique across components. It is calculated in the largest (strongly) connected component and missing elsewhere. If power iteration does not converge, a dense eigensolver is used and noted.
- Ranks give tied genes the same position. Values are rounded to 12 digits first.

## Hub candidates

Each selected metric is turned into a percentile: the share of other genes a gene beats, with ties counted as one half. The hub score is the mean of the percentiles. Genes with fewer than `min_degree` neighbours are never flagged, and ties at the last position are all included.

Degree, betweenness and eigenvector centrality are correlated, so agreement between them is weaker evidence than it looks. Well-studied genes also have more reported interactions.

## References

- Brandes U (2001) A faster algorithm for betweenness centrality. *Journal of Mathematical Sociology* 25(2):163-177. [doi:10.1080/0022250X.2001.9990249](https://doi.org/10.1080/0022250X.2001.9990249)
- Boldi P, Vigna S (2014) Axioms for centrality. *Internet Mathematics* 10(3-4):222-262. [doi:10.1080/15427951.2013.865686](https://doi.org/10.1080/15427951.2013.865686)
