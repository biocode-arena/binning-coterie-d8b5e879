#!/usr/bin/env bash
# Compiles the binner next to its sources.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cxx="${CXX:-}"
if [ -z "$cxx" ]; then
    if [ -x /opt/nbb-agent-env/bin/g++ ]; then cxx=/opt/nbb-agent-env/bin/g++; else cxx=g++; fi
fi
mkdir -p "$here/build"
objs=()
pids=()
for src in "$here"/src/*.cpp; do
    obj="$here/build/$(basename "${src%.cpp}").o"
    objs+=("$obj")
    "$cxx" -std=c++20 -O3 -fopenmp-simd -Wall -Wextra ${CXXFLAGS:-} -pthread -c "$src" -o "$obj" &
    pids+=("$!")
done
for pid in "${pids[@]}"; do wait "$pid"; done
"$cxx" -O3 -pthread -static-libstdc++ -static-libgcc "${objs[@]}" -o "$here/build/coterie"
