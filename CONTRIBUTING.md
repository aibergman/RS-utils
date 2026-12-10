# Contributing to RS-utils

## Development setup

```bash
python -m venv .venv && source .venv/bin/activate   # Python 3.11 or newer
pip install -e ".[test]"
```

Optional extras (`ase`, `bands`, `visualization`) are declared in
`pyproject.toml`. For how to run the test suite, the supported environments and
what CI exercises, see [docs/dev/testing.md](docs/dev/testing.md).

## Building the documentation

```bash
pip install sphinx myst-parser sphinx-rtd-theme
cd docs
make html SPHINXOPTS="-W --keep-going"    # warnings are errors, as in CI
```

The output is written to `docs/_build/html`. Optionally check external links
(non-blocking in CI):

```bash
python -m sphinx -b linkcheck . _build/linkcheck
```

Also run `python scripts/check_docs_cli_flags.py` from the repository root.

## Documentation policy

- User docs describe the **current behaviour only**: syntax, options and
  examples.
- Development history, task IDs, audit or evidence reports, planning notes and
  progress logs do **not** belong in `docs/`. Put them in `CHANGELOG.md`, the
  pull request description, or an issue.
- The Python API reference lives only under `docs/api`.
- Every new CLI flag must appear in `docs/cli_section.rst`. This is checked in
  CI by `scripts/check_docs_cli_flags.py`.
- The docs must build without warnings.

## Releasing

Maintainers: see [RELEASING.md](RELEASING.md).
