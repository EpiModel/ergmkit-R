# From Rust 1.101, windows-gnu libraries linked by GNU ld < 2.44 crash R at
# their first call (rust-lang/rust#159021). Sourced after toolchain.sh.
target=${CARGO_BUILD_TARGET:-x86_64-pc-windows-gnu}
if test "$target" = host-tuple; then
    target=$("$RUSTC" -vV | awk '$1 == "host:" { print $2 }')
fi
rust_version=$("$RUSTC" --version | awk '{ print $2 }')

is_before() {
    printf '%s\n' "$1" | awk -v major="$2" -v minor="$3" '{
        split($0, parts, "[.]")
        exit !(parts[1] + 0 < major || (parts[1] + 0 == major && parts[2] + 0 < minor))
    }'
}

case "$target" in
*-windows-gnu)
    if ! is_before "$rust_version" 1 101; then
        # The compiler R links with, without its options.
        compiler=$("$R_HOME/bin/R" CMD config CC)
        linker=$("${compiler%% *}" -print-prog-name=ld) || linker=
        linker_version=$("$linker" --version 2>/dev/null |
            awk 'NR == 1 && /^GNU ld/ { print $NF }') || linker_version=
        if is_before "${linker_version:-0}" 2 44; then
            cat >&2 <<MESSAGE
Rust $rust_version needs GNU ld >= 2.44 on Windows. Found: ${linker_version:-no GNU ld}.
ergmkit would install, then crash R. Build it with Rust 1.100.1. In a terminal:
  rustup toolchain install 1.100.1 --profile minimal --target x86_64-pc-windows-gnu
then in R, before installing ergmkit again:
  Sys.setenv(RUSTUP_TOOLCHAIN = "1.100.1")
Without rustup, set RUSTC and CARGO to the paths of Rust 1.100.1's executables.
MESSAGE
            exit 1
        fi
    fi
    ;;
esac
