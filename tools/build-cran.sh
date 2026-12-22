#!/bin/sh
set -eu

cd "$(git rev-parse --show-toplevel)"
output=$PWD
stage=$(mktemp -d "${TMPDIR:-/tmp}/ergmkit-cran.XXXXXXXX")
stage=$(cd "$stage" && pwd)
trap 'rm -rf "$stage"' EXIT
trap 'exit 1' HUP INT TERM

# Only the committed source belongs in a release.
git archive --prefix=ergmkit/ -o "$stage/source.tar" HEAD
tar -xf "$stage/source.tar" -C "$stage"
cd "$stage"
. ./ergmkit/src/rust/toolchain.sh
"$CARGO" vendor --locked --versioned-dirs \
    --manifest-path ergmkit/src/rust/Cargo.toml vendor >/dev/null

# Each crate has a "name version" heading in inst/COPYRIGHTS.
for crate in vendor/*; do
    echo "${crate#vendor/}"
done | LC_ALL=C sort > bundled
awk 'NF == 2 && $2 ~ /^[0-9]+\.[0-9]+\.[0-9]+/ {print $1 "-" $2}' \
    ergmkit/inst/COPYRIGHTS | LC_ALL=C sort > credited
if ! diff -u credited bundled; then
    echo "Review the Rust credits in DESCRIPTION and inst/COPYRIGHTS." >&2
    exit 1
fi

tar -cJf ergmkit/src/rust/vendor.tar.xz vendor
R CMD build ergmkit
mv ergmkit_*.tar.gz "$output/"
