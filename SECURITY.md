# Security

## Supported version

Security fixes are made for the latest release.

## Report a vulnerability

Use the private vulnerability report on the Security tab of the GitHub repository. Do not open a public issue.

## What the software does with your data

- Analyses run locally. No command opens a connection except `fetch-string` and `enrich --gprofiler`.
- Those two commands send your gene identifiers to STRING or g:Profiler. Do not use them if your gene list is confidential.
- YAML files are read with `yaml.safe_load`.
- Text from input files is escaped in the HTML report and in Markdown tables.
- An output directory that contains an input file is refused.

Reports store the input file paths, their checksums and the command line. Check them before you share a report.
