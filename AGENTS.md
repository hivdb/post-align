# Agent Rules for post-align

HIV bioinformatics toolkit that refines pairwise and multiple alignments, with codon-aware gap placement scored by BLOSUM62 and IUPAC codes.

## Architecture

- **Pipeline**: CLI commands are chained processors (`postalign/processor.py`). Intermediate processors yield `Iterable[RefSeqPair]`, output processors yield `Iterable[str]`.
- **`RefSeqPair`**: `tuple[Sequence, Sequence]`, the reference and the sequence aligned to it.
- **`Sequence`** (`postalign/models/sequence.py`): nucleotides in an `NAPositionList`, with the history of modifiers.
- **`NAPosition`, `NAPositionList`**: one nucleotide (`notation`, `pos`, `flag`, `is_gap`, `payload`) and a list of them, both written in Rust (`rust_ext/src/position.rs`).
- **Codon alignment**: the main algorithm. Sequences and short reads (`save-sam`) share one Rust implementation, `rust_ext/src/core.rs`. `postalign/processors/codon_alignment.py` is a readable Python reference with the same `codon_align()` API; both must give the same results.
- **Performance**: hot code belongs in Rust. The Python code is not compiled.

## Code Quality

- **Strict ruff**: all code must pass `ruff check` and `ruff format` using the config in `pyproject.toml` `[tool.ruff]`. Support Python 3.11 and later (Sierra and codfreq run 3.11), line length 120, single-quote style.
- **Strict mypy**: all code must pass `mypy` using the config in `pyproject.toml` `[tool.mypy]`. Every function must have complete type annotations. Use lowercase builtins (`list`, `dict`, `set`, `tuple`), `X | Y` unions, and `X | None` optionals — never import from `typing`.
- **No `Any` or `object`** in type hints — always use explicit, concrete types. If a Rust/PyO3 extension type is involved, maintain a `.pyi` stub in `stubs/` so mypy resolves it properly.
- Run `make lint` to verify both ruff and mypy before considering any change complete.

## Dependencies

- **uv** is the only dependency manager: `uv sync` and `uv run`. There is no `requirements.txt`.
- Runtime dependencies are in `pyproject.toml` `[project.dependencies]`, development ones in `[dependency-groups]`. `uv.lock` pins both.

## Common Commands

All commands use `uv run` internally. Run them via `make`:

| Command                | Description                                      |
|------------------------|--------------------------------------------------|
| `make install-dev`     | Install dependencies with uv, compile Rust       |
| `make test`            | Run test suite (`pytest tests/ -v`)              |
| `make coverage`        | Line and branch coverage of Python and Rust, fails below 90% |
| `make lint`            | Run `ruff check` + `mypy`                        |
| `make format`          | Run `ruff format` + `ruff check --fix`           |
| `make docs`            | Build the documentation (Sphinx), fails on warnings |
| `make build-rust`      | Build the Rust extension (after changes in `rust_ext`) |
| `make clean`           | Remove build artifacts, `.so`, `__pycache__`, etc|

Every maintenance script must have a target in the `Makefile`.

## Documentation

- `docs/` is in reStructuredText, built with Sphinx and published on GitHub Pages. Update it with every change that users see, and describe the change in `CHANGELOG.md`.
- Everything in `postalign/` has a docstring (ruff `D1`), with field lists for parameters: `:param x:`, `:returns:`, `:raises:`.

## Testing

- Framework: **pytest** (with **hypothesis** for property-based tests).
- Test directory: `tests/` — mirrors the `postalign/` package structure.
- Test files are prefixed with `test_`. Examples:
  - `postalign/processors/codon_alignment.py` → `tests/processors/test_codon_alignment.py`
  - `postalign/models/na_position.py` → `tests/models/test_na_position.py`
  - `postalign/utils/cigar.py` → `tests/utils/test_cigar.py`
- Shared fixtures go in `tests/conftest.py`.
- Run tests with `make test`.

## Temporary Scripts

**Never feed large chunks of code to `python` or `bash` via stdin or `-c`.** The input gets truncated and the command never terminates. Instead, write temporary scripts to a file under `/tmp` and execute them:

```sh
# Good
uv run python /tmp/my_smoke_test.py

# Bad — will hang
uv run python -c "$(cat <<'EOF'
...large code block...
EOF
)"
```
