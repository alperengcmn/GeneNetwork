# Contributing

Bug reports, corrections and new features are welcome.

## Report a problem

Open an issue with the command you ran, the complete message, the output of `genenetwork --version` and a small input file that shows the problem. Do not attach unpublished or personal data.

## Set up

```bash
python -m venv .venv
source .venv/bin/activate      # Windows: .venv\Scripts\activate
python -m pip install -e ".[dev]"
make check                     # Ruff, mypy and all tests
```

Without `make`, run `python -m ruff check .`, `python -m mypy` and `python -m pytest --cov`.

## Rules for changes

1. Add a test. For a new metric, compare it with a value derived by hand or with an independent library.
2. Never drop input records silently. Give each excluded record a disposition.
3. Return a missing value with an explanation when a quantity is undefined.
4. Do not word results as causal, essential or biologically important.
5. Keep calculations out of `cli.py`, `visualization.py` and `reporting.py`.
6. Tests must not use the internet. Mock external services.
7. Do not add real interactions to the examples without their source and licence.
8. Describe changes in `CHANGELOG.md` and update the matching page in `docs/`.
