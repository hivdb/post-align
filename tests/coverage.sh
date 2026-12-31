#!/bin/bash
# Test coverage of the Python code and of the Rust code, lines and branches: at least 90%.
# Requires: cargo install cargo-llvm-cov
set -euo pipefail
cd "$(dirname "$0")/.."
root=$PWD
export CARGO_TARGET_DIR=$root/build/coverage

# only nightly Rust measures branches; a fixed one, so that the numbers do not change by themselves
export RUSTUP_TOOLCHAIN=nightly-2026-12-30
rustup toolchain install "$RUSTUP_TOOLCHAIN" --profile minimal --component llvm-tools-preview

cd rust_ext
environment=$(cargo llvm-cov show-env --sh --branch)
eval "$environment"
cargo llvm-cov clean --workspace  # results of older builds would count as not covered
cargo test --release --no-default-features
cargo build --release

# "make install-dev" leaves an extension without instrumentation in $root, so
# the search path must begin with the instrumented one, not with $root
mkdir -p "$CARGO_TARGET_DIR/python"
library=$(find "$CARGO_TARGET_DIR/release" -maxdepth 1 -name 'libpostalign_rs.so' -o -maxdepth 1 -name 'libpostalign_rs.dylib')
cp "$library" "$CARGO_TARGET_DIR/python/postalign_rs.so"

cd "$root"
status=0
export PYTHONSAFEPATH=1 PYTHONPATH=$CARGO_TARGET_DIR/python:$root
python -m pytest tests/ -q --import-mode=importlib --cov || status=$?
cd rust_ext
cargo llvm-cov report --release --branch --fail-under-lines 90 || status=$?
cargo llvm-cov report --release --branch --json --summary-only --output-path "$CARGO_TARGET_DIR/summary.json"
python "$root/tests/check_branches.py" "$CARGO_TARGET_DIR/summary.json" 90 || status=$?
exit $status
