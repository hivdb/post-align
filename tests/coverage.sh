#!/bin/bash
# Test coverage of the Python code and of the Rust code, both at least 90%.
# Requires: rustup component add llvm-tools-preview; cargo install cargo-llvm-cov
set -euo pipefail
cd "$(dirname "$0")/.."
root=$PWD
export CARGO_TARGET_DIR=$root/build/coverage

cd rust_ext
environment=$(cargo llvm-cov show-env --sh)
eval "$environment"
cargo llvm-cov clean --profraw-only
cargo test --release --no-default-features
cargo build --release

# an instrumented extension, which hides the installed one
mkdir -p "$CARGO_TARGET_DIR/python"
library=$(find "$CARGO_TARGET_DIR/release" -maxdepth 1 -name 'libpostalign_rs.so' -o -maxdepth 1 -name 'libpostalign_rs.dylib')
cp "$library" "$CARGO_TARGET_DIR/python/postalign_rs.so"

cd "$root"
status=0
PYTHONPATH=$CARGO_TARGET_DIR/python python -m pytest tests/ -q --cov || status=$?
cd rust_ext
cargo llvm-cov report --release --fail-under-lines 90 || status=$?
exit $status
