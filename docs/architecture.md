# Architecture

```mermaid
flowchart TD
    CLI[cli] --> PIPE[pipeline]
    CLI --> CONF[config]
    PIPE --> REP[reporting]
    PIPE --> VIS[visualization]
    PIPE --> ANA[statistics, centrality, hubs, communities, coexpression, robustness, comparison, enrichment]
    ANA --> NET[network_builder, metadata]
    NET --> VAL[validation]
    VAL --> PAR[parser, integrations]
```

Arrows point to what a module uses. Analysis modules do not import the command line, figures or reports, so they can be used from Python.

| Module | Task |
| --- | --- |
| `parser` | Read tables, network files and matrices as text |
| `integrations` | Read STRING, BioGRID and MITAB files; optional web clients |
| `validation` | Check and type values; evidence classes |
| `network_builder` | Filters, merging, weights, record audit |
| `metadata` | Gene annotation |
| `statistics`, `centrality`, `hubs` | Topology |
| `communities` | Modules, modularity, partition agreement |
| `coexpression` | Correlation, p-values, multiple testing |
| `robustness` | Removal simulations |
| `comparison` | Pairwise comparison and ortholog mapping |
| `enrichment` | Over-representation, import of results |
| `visualization` | Figures |
| `exporters` | GraphML, GML, JSON, Cytoscape.js, SIF, TSV |
| `pipeline` | Complete analyses, tables, results document |
| `reporting` | Reports from the results document |

## Decisions

- **Templates and defaults are inside the package** (`genenetwork/templates`, `genenetwork/default.yaml`), not at the top level. Otherwise they would be missing after `pip install`.
- **Three modules were added** to the planned layout: `integrations`, `exporters` and `pipeline`.
- **Reports are rendered from `results.json`.** All formats therefore show the same numbers, and `genenetwork report` can recreate them later.
- **igraph and Plotly are optional.** Without them, Leiden and the interactive figure are skipped with a message.
- **Nodes are integers inside algorithms.** Python orders sets of strings differently in every process; integers avoid differences in the last digits.

## Use from Python

```python
from genenetwork.centrality import centrality_analysis
from genenetwork.communities import detect_communities
from genenetwork.network_builder import BuildConfig, build_network
from genenetwork.parser import read_interactions

table = read_interactions("data/example_interactions/control.tsv")
network = build_network(table, BuildConfig(confidence=0.4))
print(network.disposition_counts())
print(centrality_analysis(network, ["degree", "pagerank"]).table.head())
print(detect_communities(network).modularity)
```
