# Example data

All files are simulated by `scripts/make_example_data.py` with fixed seeds. The genes `SYN001` to `SYN056`, the regulators and the annotation terms are invented.

| File | Content |
| --- | --- |
| `example_interactions/control.tsv` | 114 records with scores and evidence; four contain deliberate errors |
| `example_interactions/treated.tsv` | The same network after simulated rewiring |
| `example_interactions/regulatory.tsv` | Directed activation and repression |
| `example_expression/expression.tsv` | 51 genes, 32 samples, four planted modules, missing values, one constant gene |
| `example_metadata/genes.tsv` | Gene descriptions |
| `example_metadata/annotations.tsv` | Gene sets; three follow planted modules |
| `example_metadata/ground_truth.tsv` | Planted module of every gene |
