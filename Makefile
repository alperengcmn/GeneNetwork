.PHONY: install test lint type check data examples images build clean

# A fixed time makes the example reports byte-identical between runs.
EXAMPLE_ENV = SOURCE_DATE_EPOCH=1767225600
DATA = data

install:
	python -m pip install -e ".[dev]"

test:
	python -m pytest --cov --cov-report=term-missing --cov-fail-under=90

lint:
	python -m ruff check genenetwork tests scripts
	python -m ruff format --check genenetwork tests scripts

type:
	python -m mypy

check: lint type test

data:
	python scripts/make_example_data.py

examples:
	rm -rf results/ppi results/regulatory results/coexpression
	$(EXAMPLE_ENV) genenetwork analyze --input $(DATA)/example_interactions/control.tsv --output results/ppi --network-type undirected --confidence 0.4 --metadata $(DATA)/example_metadata/genes.tsv --annotations $(DATA)/example_metadata/annotations.tsv --annotation-version "simulated 1.0" --compare-with $(DATA)/example_interactions/treated.tsv --organism "synthetic" --condition control --title "Synthetic interaction network" --config scripts/example.yaml
	$(EXAMPLE_ENV) genenetwork analyze --input $(DATA)/example_interactions/regulatory.tsv --output results/regulatory --kind regulatory --organism "synthetic" --title "Synthetic regulatory network" --config scripts/example.yaml
	$(EXAMPLE_ENV) genenetwork analyze --expression $(DATA)/example_expression/expression.tsv --output results/coexpression --threshold 0.7 --organism "synthetic" --title "Synthetic co-expression network" --config scripts/example.yaml

images: examples
	python scripts/copy_gallery.py

build:
	rm -rf dist
	python -m build
	python -m twine check dist/*

clean:
	rm -rf build dist .pytest_cache .mypy_cache .ruff_cache .coverage htmlcov
	find . -name __pycache__ -type d -prune -exec rm -rf {} +
