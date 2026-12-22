#!/bin/sh
set -eu

stage=$(mktemp -d "${TMPDIR:-/tmp}/ergmkit-tools.XXXXXXXX")
trap 'rm -rf "$stage"' EXIT
export HOME="$stage/user home" CARGO_HOME="$stage/cargo home"
unset RUSTC CARGO USERPROFILE
mkdir -p "$stage/bin" "$HOME/.cargo/bin" "$CARGO_HOME/bin"
ln -s "$(command -v awk)" "$stage/bin/awk"
ln -s "$(command -v sh)" "$stage/bin/sh"

mock_tool() {
    printf '#!/bin/sh\necho "%s %s"\n' "${1##*/}" "$2" > "$1"
    chmod +x "$1"
}

reject() {
    if PATH="$stage/bin" ./configure > "$stage/log" 2>&1; then
        echo "Expected configuration to reject $1" >&2
        exit 1
    fi
    grep -Fq "requires $1 >= 1.85" "$stage/log"
}

reject rustc
mock_tool "$stage/bin/rustc" 1.84.0
reject rustc
mock_tool "$HOME/.cargo/bin/rustc" 1.85.0
reject cargo
mock_tool "$stage/bin/cargo" 1.9.0
reject cargo
mock_tool "$CARGO_HOME/bin/cargo" 1.100.1
expected="rustc 1.85.0
cargo 1.100.1"
for script in configure configure.win; do
    test "$(PATH="$stage/bin" "./$script")" = "$expected"
done

# Explicit overrides win even when another copy would pass.
RUSTC="$stage/bin/rustc" reject rustc
CARGO="$stage/bin/cargo" reject cargo
mock_tool "$stage/bin/cargo" invalid
CARGO="$stage/bin/cargo" reject cargo
mock_tool "$stage/bin/rustc" 1.90.0
mock_tool "$stage/bin/cargo" 1.90.0
test "$(PATH="$stage/bin" ./configure)" = "rustc 1.90.0
cargo 1.90.0"
