.DEFAULT_GOAL := help

help:  ## Show this help message
	@grep -E '^[a-zA-Z_-]+:.*?## .*$$' $(MAKEFILE_LIST) | sort | \
		awk 'BEGIN {FS = ":.*?## "}; {printf "\033[36m%-20s\033[0m %s\n", $$1, $$2}'

install-dev:  ## Install dependencies and compile the Rust extension
	uv sync

test:  ## Run test suite
	uv run python -m pytest tests/ -v

coverage:  ## Measure test coverage of Python and Rust (needs cargo-llvm-cov)
	uv run bash tests/coverage.sh

lint:  ## Run ruff check + mypy
	uv run ruff check postalign/ tests/
	uv run mypy postalign/

format:  ## Run ruff format
	uv run ruff format postalign/ tests/
	uv run ruff check --fix postalign/ tests/

docs:  ## Build the documentation in docs/_build/html
	uv run --python 3.13 --group docs python -m sphinx -W --keep-going -E -b html docs docs/_build/html

build-rust:  ## Build the Rust extension
	uv sync --reinstall-package post-align

clean:  ## Remove build artifacts, .so, __pycache__, etc.
	find . -not -path './.venv/*' -type d -name __pycache__ -exec rm -rf {} + 2>/dev/null || true
	find . -not -path './.venv/*' -type f -name '*.so' -delete 2>/dev/null || true
	rm -rf docs/_build build/ dist/ *.egg-info .pytest_cache .mypy_cache

.PHONY: help install-dev test coverage lint format docs build-rust clean
