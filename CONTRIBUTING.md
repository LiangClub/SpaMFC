# Contributing to SpaMFC

Thanks for your interest in improving SpaMFC! This document describes how to set up a
development environment, run tests, and submit changes.

## Development setup

```bash
git clone https://github.com/LiangClub/SpaMFC.git
cd SpaMFC

python -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate

pip install -e ".[dev]"
```

## Running tests

```bash
pytest -q
```

## Code style

- Follow PEP 8 and keep the existing style of the module you are editing.
- Keep changes focused; avoid unrelated reformatting.
- Update docstrings when you change a public function or CLI option.

## Submitting a pull request

1. Fork the repository and create a topic branch from `main`.
2. Add or update tests for your change.
3. Make sure `pytest` and `python -m compileall` pass locally.
4. Update `README.md` / `docs/` and `CHANGELOG.md` when behavior changes.
5. Open a pull request and describe **what** changed and **why**.

## Reporting bugs

Please use the issue templates and include:

- package version, Python version and OS
- a minimal reproducible example
- the full traceback

## Security

Please do not report security issues in public issues; see [SECURITY.md](SECURITY.md).
