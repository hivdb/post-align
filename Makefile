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

benchmark:  ## Run performance benchmarks (saves JSON + generates charts)
	@mkdir -p benchmarks/data/charts
	uv run python -m pytest benchmarks/bench_codon_align.py -v \
		--benchmark-only \
		--benchmark-json=benchmarks/data/results.json
	uv run python benchmarks/generate_report.py

benchmark-report:  ## Re-generate charts from existing benchmark JSON
	uv run python benchmarks/generate_report.py

build-rust:  ## Build the Rust extension
	uv sync --reinstall-package post-align

build-ext:  ## Build Cython extensions
	uv run python setup.py build_ext --inplace

clean:  ## Remove build artifacts, .so, __pycache__, etc.
	find . -not -path './.venv/*' -type d -name __pycache__ -exec rm -rf {} + 2>/dev/null || true
	find . -not -path './.venv/*' -type f -name '*.so' -delete 2>/dev/null || true
	find . -not -path './.venv/*' -type f -name '*.c' -not -name 'codon_alignment.c' -delete 2>/dev/null || true
	rm -rf build/ dist/ *.egg-info .pytest_cache .mypy_cache

.PHONY: help install-dev test coverage lint format benchmark benchmark-report build-ext build-rust clean
