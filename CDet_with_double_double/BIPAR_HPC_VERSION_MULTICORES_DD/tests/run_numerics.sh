#!/usr/bin/env bash
set -euo pipefail
component_dir="$(cd "$(dirname "$0")/.." && pwd)"
build_dir="$(mktemp -d "${TMPDIR:-/tmp}/cos-numerics.XXXXXX")"
trap 'rm -rf "$build_dir"' EXIT
compiler="${CXX:-c++}"
flags=(-std=c++20 -O2 -fno-fast-math -ffp-contract=off -DTEST_INTEGRANDS
       -I"$component_dir/include" -I"$component_dir/main")
if [[ -n "${BOOST_INCLUDE_DIR:-}" ]]; then
    flags+=(-I"$BOOST_INCLUDE_DIR")
elif [[ -f /opt/homebrew/include/boost/version.hpp ]]; then
    flags+=(-I/opt/homebrew/include)
fi
if [[ "${SANITIZE:-0}" == 1 ]]; then
    flags+=(-O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined)
fi
"$compiler" "${flags[@]}" "$component_dir/tests/test_numerics.cpp" -o "$build_dir/test_numerics"
"$build_dir/test_numerics"
