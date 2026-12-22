# Configuration and make run in separate shells. Resolve tools in both.
find_rust_tool() {
    tool=$1
    override=$2
    if test -n "$override"; then
        set -- "$override"
    else
        set -- "$tool"
        for directory in "${CARGO_HOME:-}" "${HOME:+$HOME/.cargo}" \
                         "${USERPROFILE:+$USERPROFILE/.cargo}"; do
            if test -n "$directory"; then
                set -- "$@" "$directory/bin/$tool"
            fi
        done
    fi

    found=
    for candidate do
        if version=$("$candidate" --version 2>/dev/null); then
            # The 2024 edition requires both Cargo and rustc 1.85.
            if printf '%s\n' "$version" | awk -v name="$tool" '
                NR == 1 && $1 == name && $2 ~ /^[0-9]+\.[0-9]+\.[0-9]+([-+].*)?$/ {
                    split($2, parts, "[.]")
                    ok = parts[1] > 1 || (parts[1] == 1 && parts[2] >= 85)
                }
                END { exit !ok }
            '; then
                printf '%s\n' "$candidate"
                return 0
            fi
            found="$found $candidate reported: $version."
        fi
    done
    echo "ergmkit requires $tool >= 1.85. Tried: $*.$found" >&2
    echo "Install or update Rust with your system package manager or https://rustup.rs/." >&2
    return 1
}

RUSTC=$(find_rust_tool rustc "${RUSTC:-}") || exit 1
CARGO=$(find_rust_tool cargo "${CARGO:-}") || exit 1
export RUSTC CARGO
