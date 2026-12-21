#!/bin/sh
set -eu

# R runs make in src/. Keep extracted sources with Cargo's build artifacts.
if test -f rust/vendor.tar.xz; then
    mkdir -p rust/target
    rm -rf rust/target/vendor
    tar -xJf rust/vendor.tar.xz -C rust/target
    set -- --frozen \
        --config 'source.crates-io.replace-with="vendored-sources"' \
        --config 'source.vendored-sources.directory="rust/target/vendor"' "$@"
else
    set -- --locked "$@"
fi

exec cargo build --lib --release --manifest-path=rust/Cargo.toml "$@"
