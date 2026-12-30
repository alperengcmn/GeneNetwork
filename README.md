# GeneNetwork

**Gene Interaction Network & Systems Biology Analysis Toolkit**

GeneNetwork builds, analyses, compares and draws biological networks from local files. It keeps measured, curated, predicted and correlated interactions apart, applies explicit rules when they meet, and accounts for every input record.

> [!IMPORTANT]
> **A network shows association, not causality.** Centrality does not establish biological importance, co-expression does not show physical interaction, and simulated removal is not a gene knockout. Hub genes are reported as *computational network candidates*.

```bash
pip install ".[all]"
genenetwork analyze --input data/example_interactions/control.tsv --output my_results/
```

![HTML report](docs/images/report_preview.png)

## Contents

| Start | Methods | Results | Project |
| --- | --- | --- | --- |
| [Motivation](#scientific-motivation) | [Construction](#network-construction) | [Gallery](#visualization-gallery) | [Reproducibility](#reproducibility) |
| [Features](#key-features) | [Directed or undirected](#directed-and-undirected-networks) | [HTML report](#html-report) | [Testing](#testing) |
| [Input formats](#supported-input-formats) | [Weights](#weighted-networks) | [Example results](#example-results) | [Structure](#project-structure) |
| [Architecture](#architecture) | [Topology](#network-topology) | [Interpretation](#scientific-interpretation) | [Dependencies](#dependencies) |
| [Installation](#installation) | [Centrality](#centrality) and [hubs](#hub-gene-candidates) | [Limitations](#limitations) | [Citation](#citation) |
| [Usage](#usage) | [Modules](#community-detection) | | [License](#license) |
| [Commands](#command-line-reference) | [Co-expression](#co-expression) | | [Contributing](#contributing) |
| [Configuration](#configuration) | [Robustness](#robustness), [comparison](#network-comparison), [enrichment](#biological-enrichment) | | [Roadmap](#roadmap) and [author](#author) |

## Scientific motivation

Network figures are easy to make and easy to misread. Common shortcuts change the result without any error message:

| Shortcut | What goes wrong |
| --- | --- |
| Mixing binding assays and co-expression in one score | A correlation looks like a physical interaction |
| Using a confidence score as a distance | The most reliable edges become the longest |
| Reporting one diameter for a disconnected network | The value describes only a part of it |
| Running Louvain once | An unstable partition looks definite |
| Correcting only the strongest correlations | The false discovery rate is wrong |
| Dropping unreadable lines | Interactions disappear and nobody notices |

GeneNetwork makes each of these decisions visible, documents it and tests it.

## Key features

- **Nothing disappears silently.** An audit table lists what happened to every input line.
- **Evidence classes.** Experimental, database, predicted and correlation records are not mixed unless you ask for it.
- **Directed, undirected, weighted and signed networks**, with self-interactions and isolated genes preserved.
- **Seven centralities**, hub candidate rankings, and clear answers for disconnected networks.
- **Louvain, Leiden and greedy modularity**, with a stability measure for stochastic algorithms.
- **Co-expression networks** with four multiple testing corrections and correct handling of missing values.
- **Removal simulations, network comparison and enrichment analysis.**
- **Twelve publication-quality figures**, an interactive network, and HTML, Markdown and JSON reports.
- **Works offline.** STRING and g:Profiler are contacted only by two explicit commands.

## Supported input formats

| Format | Extension or option | Notes |
| --- | --- | --- |
| Table | `.csv`, `.tsv`, `.txt` | Header with source and target gene |
| Edge list | `.edgelist`, `.edges`, `.txt` | `gene gene [weight]`, no header |
| SIF | `.sif` | Isolated genes supported |
| GraphML, GML | `.graphml`, `.gml` | Direction is taken from the file |
| JSON | `.json`, `.cyjs` | Node-link and Cytoscape.js |
| Cytoscape edge table | `.csv` | Names such as `A (pp) B` |
| STRING | `--input-format string` | Links files and API tables |
| BioGRID TAB 3.0 | `--input-format biogrid` | |
| PSI-MITAB, IntAct | `.mitab` | MITAB 2.5 to 2.7 |
| Expression matrix | `.csv`, `.tsv` | `--genes-as rows` or `columns` |

All files can be compressed with gzip. Interaction tables use these columns; common alternative names are recognised, and `--column source_gene=MyColumn` maps any other:

| Column | Required | Meaning |
| --- | --- | --- |
| `source_gene`, `target_gene` | yes | Gene or protein identifiers |
| `interaction_type` | no | For example physical, activation, repression |
| `confidence_score` | no | 0 to 1, or another range with `--confidence-scale` |
| `evidence_source` | no | Assay, database or method |
| `evidence_class` | no | experimental, database, predicted, correlation |
| `direction` | no | directed, reverse or undirected |
| `weight` | no | Tie strength; negative values are stored with a sign |

Other columns are kept as edge attributes.

## Architecture

```mermaid
flowchart LR
    A[Input files] --> B[Parser]
    B --> C[Validation]
    C --> D[Network builder]
    E[Expression matrix] --> F[Co-expression]
    F --> D
    D --> G[Statistics and centrality]
    D --> H[Modules]
    D --> I[Robustness]
    D --> J[Comparison]
    H --> K[Enrichment]
    G & H & I & J & K --> L[Results document]
    L --> M[HTML, Markdown, JSON]
    L --> N[Figures and tables]
```

Analysis modules do not depend on the command line, figures or reports. See [architecture](docs/architecture.md).

## Installation

GeneNetwork needs Python 3.11 or newer. Get the source code first and open a terminal in its folder.

### pip

```bash
python -m venv .venv
source .venv/bin/activate      # Windows: .venv\Scripts\activate
pip install .
genenetwork --version
```

### Conda

```bash
conda env create -f environment.yml
conda activate genenetwork
pip install --no-deps .
```

### Optional parts

| Command | Adds |
| --- | --- |
| `pip install ".[leiden]"` | Leiden algorithm through python-igraph (GPL licence) |
| `pip install ".[interactive]"` | Interactive network through Plotly |
| `pip install ".[all]"` | Both |
| `pip install -e ".[dev]"` | Everything for development |

Without them the other analyses still run, and the report names what was left out.

## Usage

```mermaid
flowchart TD
    A{What do you have?} -->|Interaction table or network file| B[genenetwork analyze --input]
    A -->|Expression matrix| C[genenetwork analyze --expression]
    A -->|Only gene names| D[genenetwork fetch-string]
    D --> B
    B --> E[Check record_audit.tsv and issues.tsv]
    C --> E
    E --> F[Read report.html]
    F --> G[Repeat with other thresholds]
```

**Complete analysis** with metadata, enrichment and a second network:

```bash
genenetwork analyze \
  --input data/example_interactions/control.tsv \
  --output my_results/ \
  --network-type undirected \
  --confidence 0.70 \
  --centrality all \
  --metadata data/example_metadata/genes.tsv \
  --annotations data/example_metadata/annotations.tsv \
  --annotation-version "simulated 1.0" \
  --compare-with data/example_interactions/treated.tsv \
  --format all
```

**Regulatory network:**

```bash
genenetwork analyze --input data/example_interactions/regulatory.tsv \
  --kind regulatory --output my_regulatory/
```

**Co-expression network:**

```bash
genenetwork coexpression --input data/example_expression/expression.tsv \
  --method spearman --threshold 0.7 --alpha 0.05 --output my_coexpression/
```

**Compare two conditions:**

```bash
genenetwork compare \
  --input data/example_interactions/control.tsv --condition control \
  --input data/example_interactions/treated.tsv --condition treated \
  --output my_comparison/
```

**Simulated removal of chosen genes:**

```bash
genenetwork robustness --input data/example_interactions/control.tsv \
  --remove SYN001,SYN019 --output my_robustness/
```

**Real data from STRING** (needs internet; sends the gene names to STRING):

```bash
printf 'TP53\nMDM2\nCDKN1A\nATM\nCHEK2\n' > genes.txt
genenetwork fetch-string --genes genes.txt --species 9606 --score 700 --output string.tsv
genenetwork analyze --input string.tsv --input-format string --organism "Homo sapiens" --output string_results/
```

The package can also be used [from Python](docs/architecture.md#use-from-python).

## Command line reference

| Command | Purpose |
| --- | --- |
| `analyze` | Complete analysis with tables, figures and reports |
| `build` | Validate, filter, merge and export networks |
| `centrality` | Centralities and hub candidates |
| `communities` | Network modules |
| `coexpression` | Co-expression network from a matrix |
| `robustness` | Removal simulations |
| `compare` | Compare two or more networks |
| `enrich` | Test gene lists or modules, import results, or use g:Profiler |
| `visualize` | Network figures only |
| `report` | Render reports again from `results.json` |
| `fetch-string` | Download a STRING network |

| Common option | Meaning |
| --- | --- |
| `--input`, `-i` | Input file; repeat to merge |
| `--output`, `-o` | Output directory |
| `--network-type` | `auto`, `undirected` or `directed` |
| `--confidence` | Minimum confidence from 0 to 1 |
| `--confidence-scale` | Upper bound of the scores in the file; 1000 for STRING links files |
| `--threshold` | Minimum absolute correlation |
| `--config` | YAML configuration |
| `--seed`, `--threads` | Random seed and worker processes |

`genenetwork COMMAND --help` lists every option. Exit codes: 0 success, 1 a problem with data or settings, 2 wrong command line usage. Progress goes to standard error and results to standard output.

## Network construction

1. Lines that cannot be read, and records with missing genes or invalid values, are set aside with a reason.
2. Filters for type, evidence class and confidence act on single records.
3. Records for the same gene pair are merged. One evidence class is primary; scores are combined inside that class only.
4. Genes that lose all edges stay as isolated nodes.

| Evidence class | Rank | Example |
| --- | --- | --- |
| experimental | 1 | Two-hybrid, co-immunoprecipitation, ChIP-seq |
| database | 2 | Curated pathway |
| predicted | 3 | Text mining, homology |
| unspecified | 4 | No information |
| correlation | 5 | Co-expression |

If a pair has an experimental and a correlation record, the edge is scored from the experiment. The correlation is kept as `used_secondary` in the audit and named in the edge attributes. `evidence_policy: combine` or `error` changes this. Several files are merged on records, so the same rules apply. Details: [methodology](docs/methodology.md).

## Directed and undirected networks

| Network | Type | Reason |
| --- | --- | --- |
| Protein-protein interaction | undirected | Binding is symmetric |
| Gene regulation | directed | Regulator and target differ |
| Co-expression | undirected | Correlation is symmetric |

`auto` builds a directed network only if every valid record has a direction. A co-expression network cannot be directed, and a regulatory network cannot be undirected. Modules and removal simulations ignore direction, and the report says so.

## Weighted networks

Weights are **strengths**: larger means closer. Path-based metrics need lengths, so strength w is converted to 1/w by default. The alternatives are 1 - w and -ln w. The network is weighted only if every used record has a value; scales are never mixed.

## Network topology

Nodes, edges, density, components, degree distribution, clustering, transitivity, assortativity, diameter and average path length are reported, and reciprocity and strong components for directed networks.

In a disconnected network, diameter and path length describe the largest component only. The report names that component and its size. Definitions: [network metrics](docs/network_metrics.md).

## Centrality

n genes, d(u,v) shortest path length, σ number of shortest paths, r reachable genes, w strength:

| Metric | Definition |
| --- | --- |
| Degree | $C_D(v) = \dfrac{k_v}{n-1}$ |
| Betweenness | $C_B(v) = \dfrac{1}{P}\displaystyle\sum_{s \ne v \ne t} \dfrac{\sigma_{st}(v)}{\sigma_{st}}$, P pairs without v |
| Closeness | $C_C(v) = \dfrac{r}{n-1} \cdot \dfrac{r}{\sum_u d(u,v)}$ |
| Harmonic | $C_H(v) = \dfrac{1}{n-1}\displaystyle\sum_{u \ne v} \dfrac{1}{d(u,v)}$ |
| Eigenvector | $\lambda x_v = \displaystyle\sum_u w_{uv} x_u$ |
| PageRank | $p_v = \dfrac{1-\alpha}{n} + \alpha \displaystyle\sum_u p_u \dfrac{w_{uv}}{\sum_z w_{uz}}$, α = 0.85 |
| k-core | Largest k such that v is in a subgraph with minimum degree k |

Undefined values stay missing and get a note. Eigenvector centrality, for example, is given only for the largest (strongly) connected component.

## Hub gene candidates

Genes can be ranked by one metric or several. Each metric becomes a percentile, and the hub score is their mean. By default the top 10 by degree, betweenness and eigenvector centrality are flagged. Tied genes are included, and genes with one neighbour are never flagged.

> Network centrality does not automatically establish biological importance or causality. Well-studied genes have more known interactions and therefore look more central.

## Community detection

| Algorithm | Deterministic | Note |
| --- | --- | --- |
| Louvain (default) | no | Repeated with 10 seeds |
| Leiden | no | Connected modules; needs python-igraph |
| Greedy modularity | yes | Tends to large modules |
| Connected components | yes | No optimisation |

$$Q = \sum_c \left[ \frac{L_c}{m} - \gamma \left( \frac{K_c}{2m} \right)^2 \right]$$

L꜀ is the edge weight inside module c, K꜀ its total degree, m the total edge weight and γ the resolution. The best of all runs is kept, and the mean adjusted Rand index shows how much the runs agree. Modules are numbered by size and never named by function. See [community detection](docs/community_detection.md).

## Co-expression

Pearson, Spearman and partial correlations are tested with

$$t = r \sqrt{\frac{df}{1 - r^2}}, \qquad df = n - 2 - k$$

where k is the number of controlled genes (0 for Pearson and Spearman).

A pair enters the network if |r| reaches the threshold **and** the adjusted p-value is at most alpha. The correction covers all tested pairs, not only the strong ones. Benjamini-Hochberg is the default; Benjamini-Yekutieli, Holm and Bonferroni are available.

Constant genes are excluded and listed. Missing values are handled pair by pair, and Spearman ranks are recalculated for each pair. Edges have the evidence class `correlation` and a sign. See [co-expression analysis](docs/coexpression_analysis.md).

## Robustness

Genes are removed at random, by degree or by betweenness, and edges at random. The curves show the largest component and the fragmentation of the rest. The robustness index is the mean share of genes in the largest component; a complete graph has 0.5.

These are **computational perturbation simulations**, not predictions of knockout phenotypes. See [robustness analysis](docs/robustness_analysis.md).

## Network comparison

Shared and unique genes and edges, Jaccard index, overlap coefficient, degree distribution distances, rank changes and module agreement are reported for each pair of networks. Because edges can only be shared between shared genes, edge Jaccard is also given for the shared genes alone.

Networks that differ in kind, direction or organism are refused unless you add `--allow-incompatible`. To compare species, supply a one-to-one ortholog table with `--node-map`.

## Biological enrichment

| Source | How |
| --- | --- |
| Local gene sets | GMT, or a table with `term_id`, `gene`, `term_name`, `category` |
| g:Profiler | `enrich --gprofiler --organism hsapiens`: GO, Reactome |
| Existing results | `enrich --results` with a g:Profiler or Enrichr export |

The local test is a one-sided hypergeometric test. The report states the background, organism, annotation source and version. No gene sets are included: use current GO or Reactome files, and KEGG if your licence allows it. For local enrichment of a gene list, `--background` is required, because the result depends on it.

```bash
cut -f1 data/example_metadata/genes.tsv | tail -n +2 > background.txt
genenetwork enrich --modules results/ppi/tables/module_membership.tsv \
  --annotations data/example_metadata/annotations.tsv \
  --background background.txt --output my_enrichment/
```

## Visualization gallery

All images come from the synthetic example data.

| | |
| --- | --- |
| ![Interaction network](docs/images/ppi_network.png) Full network | ![Hub candidates](docs/images/hubs.png) Hub candidates |
| ![Modules](docs/images/communities.png) Modules | ![Regulatory network](docs/images/regulatory_network.png) Directed, signed network |
| ![Evidence](docs/images/evidence.png) Interaction evidence | ![Modularity](docs/images/modularity.png) Modularity |
| ![Centrality](docs/images/centrality.png) Centrality comparison | ![Degree distribution](docs/images/degree_distribution.png) Degree distribution |
| ![Co-expression heatmap](docs/images/coexpression_heatmap.png) Co-expression heatmap | ![Correlations](docs/images/correlation_distribution.png) Correlation distribution |
| ![Robustness](docs/images/robustness.png) Robustness curves | ![Enrichment](docs/images/enrichment.png) Enriched terms |
| ![Comparison](docs/images/comparison.png) Network comparison | ![Co-expression network](docs/images/coexpression_network.png) Co-expression network |

Figures are saved as PNG and SVG. Layouts are deterministic, separate components never overlap, and each network figure states that positions are not measurements. Colours are chosen for colour-blind readers and are always combined with line styles, marker shapes or labels.

## HTML report

`report.html` is one file with all static figures inside, so it can be sent and opened without internet. It contains the inputs with checksums, parameters, data checks, results, limitations that apply to this analysis, software versions and references for the methods used. The preview is at the top of this page.

| Output | Content |
| --- | --- |
| `report.html`, `report.md`, `results.json` | Reports |
| `tables/` | All results as TSV, with `record_audit.tsv` and `issues.tsv` |
| `network/` | GraphML, GML, JSON, Cytoscape.js, SIF and TSV |
| `figures/` | PNG, SVG and the interactive network |

## Example results

The example network was simulated with four modules and one hub in each. GeneNetwork recovers this structure:

| Check | Result |
| --- | --- |
| Planted hubs `SYN001`, `SYN019`, `SYN034`, `SYN046` | Ranks 1 to 4 of 56 genes |
| Co-expression modules | All 40 planted genes in the correct module; no noise gene connected |
| Planted annotation terms | 3 of 3 significant, no other term |
| Deliberate input errors | 4 of 4 reported in the audit |
| Interaction modules | 5 found instead of 4 (Q = 0.590) |

The last row is typical: modules found by topology need not match the true groups exactly. The complete reports are in [`results/`](results/).

## Configuration

Copy [`genenetwork/default.yaml`](genenetwork/default.yaml), change what you need and pass it with `--config`. Command line options have priority, and unknown keys are rejected.

```yaml
seed: 7
network:
  confidence: 0.7
  evidence_classes: [experimental, database]
communities:
  algorithm: leiden
  resolution: 1.2
robustness:
  replicates: 200
```

## Scientific interpretation

| You see | You may say | You may not say |
| --- | --- | --- |
| A high centrality | The gene is central in this network | The gene is important or essential |
| A module | These genes are densely connected | These genes form a pathway |
| An enriched term in a module | The annotation is over-represented | The module performs this function |
| A strong correlation | The profiles vary together | One gene regulates the other |
| A fast collapse after removal | Connectivity depends on few nodes | A knockout would be lethal |

## Limitations

- Interaction data are incomplete and favour well-studied genes.
- Results depend on thresholds. Repeat important analyses with several values.
- There is no null model, so centrality, modularity and comparison values have no significance.
- Identifiers are not translated between systems.
- All data are held in memory, and networks above 2000 genes are not drawn.

More: [scientific limitations](docs/scientific_limitations.md).

## Reproducibility

- All random steps use `--seed`. The number of threads does not change results.
- `results.json` stores the configuration, versions, input checksums and command line.
- With a fixed `SOURCE_DATE_EPOCH`, repeated runs on the same system give identical files. `make examples` recreates `results/` this way.
- Other versions of the numerical libraries can change the last digits or a module border.

## Testing

```bash
pip install -e ".[dev]"
pytest --cov
```

Release 1.0.0 was checked on Linux:

| Check | Result |
| --- | --- |
| Test suite, Python 3.13 | 334 passed |
| Coverage with branches | 99% |
| Python 3.11, 3.12 and 3.13; oldest allowed dependencies; installation without optional packages | passed |
| Ruff and mypy in strict mode | no findings |

How the calculations are validated:

- Network statistics, centralities and modularity against values derived by hand on small graphs.
- Betweenness against a separate implementation that lists all shortest paths, for directed, undirected, weighted and unweighted graphs.
- Six centralities against python-igraph on Zachary's karate club network.
- Correlations, p-values and false discovery rates against SciPy, pair by pair.
- Enrichment p-values against binomial coefficients.
- Modules against planted partitions, and robustness against a direct recount.

External services are mocked in the tests. The STRING and g:Profiler clients and the BioGRID and IntAct readers were also tried once with real data (STRING 12.5, BioGRID 5.0.264).

The GitHub Actions workflow runs the tests on Linux, macOS and Windows with Python 3.11 to 3.13.

## Project structure

```text
GeneNetwork/
├── genenetwork/        package, with default.yaml and templates/
├── tests/              test suite
├── data/               synthetic example data
├── results/            example analyses
├── docs/               methods, limitations and images
├── scripts/            create the example data and the gallery
├── .github/workflows/  continuous integration
├── pyproject.toml      metadata, dependencies and tool settings
├── environment.yml     Conda environment
└── Makefile            check, examples, build
```

## Dependencies

| Package | Use |
| --- | --- |
| NetworkX | Graphs and most algorithms |
| NumPy, SciPy, pandas | Calculations, statistics, tables |
| Matplotlib, seaborn | Figures |
| Jinja2, Typer, PyYAML | Reports, command line, configuration |
| python-igraph (optional) | Leiden algorithm |
| Plotly (optional) | Interactive network |

## Citation

Use the *Cite this repository* button on GitHub or [`CITATION.cff`](CITATION.cff). Please also cite the methods and databases you used; each report lists the methods.

- Hagberg AA, Schult DA, Swart PJ (2008) Exploring network structure, dynamics, and function using NetworkX. [doi:10.25080/TCWV9851](https://doi.org/10.25080/TCWV9851)
- Szklarczyk D et al. (2023) The STRING database in 2023. *Nucleic Acids Research* 51(D1):D638-D646. [doi:10.1093/nar/gkac1000](https://doi.org/10.1093/nar/gkac1000)
- Kolberg L et al. (2023) g:Profiler. *Nucleic Acids Research* 51(W1):W207-W212. [doi:10.1093/nar/gkad347](https://doi.org/10.1093/nar/gkad347)

## License

[MIT](LICENSE). The optional python-igraph package has a GPL licence. Databases have their own terms.

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md), and [SECURITY.md](SECURITY.md) for security problems.

## Roadmap

- Null models by degree-preserving rewiring, for the significance of clustering and modularity
- Soft thresholding for co-expression
- Propagation of GO parents from an ontology file
- Stratified comparison of more than two networks in one figure

## Author

**Alperen Göçmen**, Department of Molecular Biology and Genetics, Uşak University
