# Scientific limitations

## What an edge means

| Evidence | It can show | It does not show |
| --- | --- | --- |
| Physical interaction | Two proteins can bind in the assay | Binding in your tissue, function or regulation |
| Genetic interaction | A combined effect on a phenotype | Physical contact |
| Regulatory record | A reported regulator and target | Activity in your condition |
| Database association | A database connects the genes | One specific mechanism |
| Prediction | A model finds the link plausible | An observation |
| Co-expression | Profiles vary together | Binding, regulation or its direction |

No result of this software establishes causality.

## Data

- Interaction data are incomplete, and missing edges are not evidence of no interaction.
- Well-studied genes have more recorded interactions, which raises their centrality.
- Databases exchange records, so several sources can go back to one experiment.
- Spreadsheet programs turn some gene symbols into dates. GeneNetwork warns but cannot restore them ([Ziemann et al. 2016](https://doi.org/10.1186/s13059-016-1044-7)).
- Identifiers are not translated. Use one identifier type in all files.

## Topology

- Hub candidates describe a position in one network. Studies found a relation between centrality and essentiality in some protein networks ([Jeong et al. 2001](https://doi.org/10.1038/35075138); [Hahn and Kern 2005](https://doi.org/10.1093/molbev/msi072)), but this does not hold for each gene or data set.
- No power law is fitted. Many networks called scale-free do not pass strict tests ([Broido and Clauset 2019](https://doi.org/10.1038/s41467-019-08746-5)).
- Results change with the confidence threshold. Repeat important analyses with several values.
- Betweenness and closeness depend on how scores are turned into lengths.
- No null model or permutation test is included, so centrality, modularity and comparison values have no significance.

## Software

- All data are held in memory.
- Exact betweenness takes time proportional to genes × edges. Use `betweenness_samples` for large networks.
- Networks above 2000 genes are not drawn. Open the export in Cytoscape instead.
- KEGG data are not included or downloaded. You can supply your own gene sets if your licence allows it.
- GO parents are not propagated for local annotations. Supply gene sets that already include them.
