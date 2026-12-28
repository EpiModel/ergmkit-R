#!/bin/sh
set -eu

stage=$(mktemp -d "${TMPDIR:-/tmp}/ergmkit-tools.XXXXXXXX")
trap 'rm -rf "$stage"' EXIT
export HOME="$stage/user home" CARGO_HOME="$stage/cargo home"
unset RUSTC CARGO USERPROFILE
mkdir -p "$stage/bin" "$HOME/.cargo/bin" "$CARGO_HOME/bin"
ln -s "$(command -v awk)" "$stage/bin/awk"
ln -s "$(command -v sh)" "$stage/bin/sh"
ln -s "$(command -v cat)" "$stage/bin/cat"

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

# On Windows, Rust 1.101 needs GNU ld 2.44.
export R_HOME="$stage/R home"
mkdir -p "$R_HOME/bin"
printf '#!/bin/sh\necho "gcc -std=gnu2x"\n' > "$R_HOME/bin/R"
printf '#!/bin/sh\necho ld\n' > "$stage/bin/gcc"
chmod +x "$R_HOME/bin/R" "$stage/bin/gcc"

accepts() {
    mock_tool "$stage/bin/rustc" "$1"
    printf '#!/bin/sh\necho "%s"\n' "$2" > "$stage/bin/ld"
    chmod +x "$stage/bin/ld"
    PATH="$stage/bin" ./configure.win > "$stage/log" 2>&1
}

refuses() {
    if accepts "$1" "$2"; then
        echo "Expected configure.win to refuse Rust $1 with $2" >&2
        exit 1
    fi
    grep -Fq "needs GNU ld >= 2.44 on Windows. Found: $3." "$stage/log"
    grep -Fq 'Sys.setenv(RUSTUP_TOOLCHAIN = "1.100.1")' "$stage/log"
}

accepts 1.100.1 "GNU ld (GNU Binutils) 2.43.1"
accepts 1.101.0 "GNU ld (GNU Binutils) 2.44"
accepts 1.101.0 "GNU ld (GNU Binutils) 2.45.1"
refuses 1.101.0 "GNU ld (GNU Binutils) 2.43.1" 2.43.1
refuses 1.102.0-nightly "GNU ld (GNU Binutils) 2.43.1" 2.43.1
refuses 1.101.0 "another linker" "no GNU ld"
CARGO_BUILD_TARGET=aarch64-pc-windows-gnullvm accepts 1.101.0 "another linker"
