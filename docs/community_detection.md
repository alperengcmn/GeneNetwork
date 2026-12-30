# Community detection

All algorithms work on the undirected network without self-interactions, so their modularity values can be compared.

Modularity compares edges inside modules with the number expected at random for the same degrees:

Q = Σ over modules c of [ L꜀/m - γ (K꜀ / 2m)² ]

L꜀ is the edge weight inside the module, K꜀ the sum of its weighted degrees, m the total edge weight and γ the resolution.

| Algorithm | Behaviour | Limits |
| --- | --- | --- |
| `louvain` | Moves genes, then merges modules, repeatedly | Stochastic; can return badly connected modules |
| `leiden` | Louvain with a refinement step; modules are connected | Stochastic; needs python-igraph |
| `greedy` | Joins the pair of modules that raises Q most | Deterministic; tends to large modules |
| `components` | Connected components | No optimisation |

## Stochastic results

Louvain and Leiden depend on the order in which genes are visited. GeneNetwork runs them `runs` times (default 10) with consecutive seeds, keeps the partition with the highest modularity, and reports the mean adjusted Rand index between runs. Values near 1 mean stable modules. With low values, do not interpret single module borders.

## What modularity cannot do

- Small modules can be merged in large networks. This resolution limit is a property of the measure. Raise `resolution` to look for smaller modules.
- Random networks also have modules and a positive Q. A high Q is not a significance test.
- Every gene belongs to exactly one module, although proteins often take part in several processes.
- Module numbers only rank size. A module gets no functional name; use enrichment and report its background.

## References

- Newman MEJ, Girvan M (2004) *Physical Review E* 69:026113. [doi:10.1103/PhysRevE.69.026113](https://doi.org/10.1103/PhysRevE.69.026113)
- Clauset A, Newman MEJ, Moore C (2004) *Physical Review E* 70:066111. [doi:10.1103/PhysRevE.70.066111](https://doi.org/10.1103/PhysRevE.70.066111)
- Blondel VD et al. (2008) *Journal of Statistical Mechanics* P10008. [doi:10.1088/1742-5468/2008/10/P10008](https://doi.org/10.1088/1742-5468/2008/10/P10008)
- Traag VA, Waltman L, van Eck NJ (2019) *Scientific Reports* 9:5233. [doi:10.1038/s41598-019-41695-z](https://doi.org/10.1038/s41598-019-41695-z)
- Fortunato S, Barthélemy M (2007) *PNAS* 104(1):36-41. [doi:10.1073/pnas.0605965104](https://doi.org/10.1073/pnas.0605965104)
- Hubert L, Arabie P (1985) *Journal of Classification* 2:193-218. [doi:10.1007/BF01908075](https://doi.org/10.1007/BF01908075)
