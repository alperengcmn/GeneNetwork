# Robustness analysis

These are **computational perturbation simulations**. Removing a node from a graph is not a gene knockout: dosage, compensation, dynamics and cell viability are not modelled.

| Strategy | Removes |
| --- | --- |
| `random_nodes` | Genes in random order, averaged over replicates |
| `degree` | The gene with the highest degree first |
| `betweenness` | The gene with the highest betweenness first |
| `random_edges` | Edges in random order, averaged over replicates |

Direction is ignored. With `recalculate: true` the ranking is updated at every step of the removal grid. Ties are broken by gene name. Random runs have separate seeds derived from `--seed`; bands show the 2.5 to 97.5 percentiles.

## Measures

| Column | Meaning |
| --- | --- |
| `lcc_fraction` | Largest component divided by the **original** number of genes |
| `lcc_fraction_of_remaining` | Largest component divided by the remaining genes |
| `fragmentation` | 1 - Σ s(s - 1) / (N(N - 1)): share of remaining gene pairs without a path |
| `robustness_index` | Area under `lcc_fraction` over the removed fraction, divided by its range |
| `fraction_removed_to_halve_lcc` | First tested fraction with half of the initial largest component |

The index is 0.5 for a complete graph, where every removal only takes the gene itself. It follows the idea of Schneider et al., who average the largest component over all removal steps; here the average is taken over the grid. Compare indices only between runs with the same `steps` and `max_fraction`.

## References

- Schneider CM et al. (2011) *PNAS* 108(10):3838-3841. [doi:10.1073/pnas.1009440108](https://doi.org/10.1073/pnas.1009440108)
- Borgatti SP (2006) *Computational and Mathematical Organization Theory* 12:21-34. [doi:10.1007/s10588-006-7084-x](https://doi.org/10.1007/s10588-006-7084-x)
