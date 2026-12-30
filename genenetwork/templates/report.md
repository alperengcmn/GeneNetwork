{% macro pairs(rows, left, right) %}
| {{ left }} | {{ right }} |
| --- | --- |
{% for key, value in rows %}
| {{ key | cell }} | {{ value | cell }} |
{% endfor %}
{% endmacro %}
{% macro grid(table, file) %}
{% if table.rows %}
| {{ table.columns | join(" | ") }} |
| {% for flag in table.numeric %}{{ "---:" if flag else "---" }}{{ " | " if not loop.last }}{% endfor %} |
{% for row in table.rows %}
| {% for cell in row %}{{ cell | cell }}{{ " | " if not loop.last }}{% endfor %} |
{% endfor %}

{% if table.total > table.rows | length %}
Showing {{ table.rows | length }} of {{ table.total }} rows. Full table: `tables/{{ file }}.tsv`.
{% endif %}
{% else %}
No rows.
{% endif %}
{% endmacro %}
{% macro notes(items) %}
{% for item in items %}
- {{ item }}
{% endfor %}
{% endmacro %}
# {{ doc.analysis.title }}

{{ doc.software.name }} {{ doc.software.version }} | {{ doc.analysis.timestamp }} | seed {{ doc.analysis.seed }}

## Executive summary

{% for sentence in interpretation %}
- {{ sentence }}
{% endfor %}

## Data and methods

| Input | Format | Records | SHA-256 |
| --- | --- | ---: | --- |
{% for item in doc.inputs %}
| {{ (item.path or item.name) | cell }} | {{ item.format }} | {{ item.records }} | {{ item.sha256 | cell }} |
{% endfor %}

- Network type: {{ doc.network.kind | replace("_", " ") }}, {{ "directed" if doc.network.directed else "undirected" }}, {{ "weighted" if doc.network.weighted else "unweighted" }}
- Organism: {{ doc.network.organism or "not given" }}
- Condition: {{ doc.network.condition or "not given" }}

### Construction parameters

{{ pairs(tables.parameters, "Parameter", "Value") }}

### What happened to each input record

{{ pairs(tables.dispositions, "Outcome", "Records") }}

{% if doc.network.issues %}
### Data checks

| Severity | Check | Count | Example |
| --- | --- | ---: | --- |
{% for issue in doc.network.issues %}
| {{ issue.severity }} | {{ issue.code | replace("_", " ") }} | {{ issue.count }} | {{ issue.example | cell }} |
{% endfor %}
{% endif %}

## Network statistics

{{ pairs(tables.statistics, "Statistic", "Value") }}

{% if doc.statistics and doc.statistics.path_note %}
{{ doc.statistics.path_note }}
{% endif %}

## Results

{% if doc.hubs %}
### Hub gene candidates

Criterion: {{ doc.hubs.criterion }}. Each gene is a {{ doc.hubs.label }}, not a proven key gene.

{{ grid(tables.hubs, "hub_ranking") }}
{{ notes(doc.hubs.notes) }}
{% endif %}

{% if doc.centrality %}
### Centrality

{{ grid(tables.centrality, "centrality") }}
{{ notes(doc.centrality.notes) }}
{% endif %}

{% if doc.communities %}
### Community summaries

Algorithm: {{ doc.communities.algorithm }}. Modularity: {{ doc.communities.modularity | show }}.

{{ grid(tables.modules, "modules") }}
{{ notes(doc.communities.notes) }}
{% endif %}

{% if doc.coexpression %}
### Co-expression

{{ pairs(tables.coexpression, "Quantity", "Value") }}

{{ grid(tables.associations, "coexpression") }}
{{ notes(doc.coexpression.notes) }}
{% endif %}

{% if doc.robustness %}
### Robustness (computational perturbation simulation)

{{ grid(tables.robustness, "robustness_summary") }}
{{ notes(doc.robustness.notes) }}
{% endif %}

{% if doc.comparisons %}
{% for item in doc.comparisons %}
### Comparison: {{ item.first }} and {{ item.second }}

{{ pairs(tables.comparisons[loop.index0], "Quantity", "Value") }}
{% if item.differences %}

Differences in definition: {{ item.differences | join("; ") }}.
{% endif %}

{{ notes(item.notes) }}
{% endfor %}
{% endif %}

{% if doc.enrichment %}
### Enrichment

Annotation: {{ doc.enrichment.annotation.source }}, version {{ doc.enrichment.annotation.version or "not given" }}, retrieved {{ doc.enrichment.annotation.retrieved or "not given" }}, organism {{ doc.enrichment.annotation.organism or "not given" }}. Background: {{ doc.enrichment.parameters.background or "not given" }}.

{{ grid(tables.enrichment, "enrichment") }}
{{ notes(doc.enrichment.notes) }}
{% endif %}

{% if figures %}
## Figures

{% for figure in figures %}
### {{ figure.title }}

{% if figure.image %}
![{{ figure.title }}]({{ figure.image }})

{{ figure.caption }}
{% else %}
{% for file in figure.files %}
[{{ file }}]({{ file }})
{% endfor %}
{% endif %}

{% endfor %}
{% endif %}
{% if doc.skipped %}
## Not included

{% for name, reason in doc.skipped.items() %}
- {{ name | replace("_", " ") | replace(":", ": ") }}: {{ reason }}
{% endfor %}
{% endif %}

## Interpretation

The statements in the executive summary describe network structure. Network association and centrality do not establish causality or biological importance.

## Limitations

{{ notes(doc.limitations) }}

## Reproducibility

- Python {{ doc.software.python }}, {% for name, version in doc.software.dependencies.items() if version %}{{ name }} {{ version }}{{ ", " if not loop.last }}{% endfor %}

{% if doc.analysis.command %}
```
{{ doc.analysis.command }}
```
{% endif %}

## References

{% for item in references %}
{{ loop.index }}. {{ item }}
{% endfor %}
