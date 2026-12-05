#!/bin/bash
set -eo pipefail
: "${PREFIX:?}"

build_dir=cmake-build-conda
configure_args=()
install_args=()
case "$#:${1:-}" in
    0:) ;;
    1:--cpu-only)
        build_dir=cmake-build-conda-cpu
        configure_args=(-DCMAKE_BUILD_TYPE=Release -DCMAKE_DISABLE_FIND_PACKAGE_CUDA=ON)
        install_args=(--component varigraph_runtime)
        ;;
    *) echo "Usage: bash build.sh [--cpu-only]" >&2; exit 2 ;;
esac

cmake -S . -B "$build_dir" -DCMAKE_INSTALL_PREFIX="$PREFIX" "${configure_args[@]}"
cmake --build "$build_dir" --parallel "${CPU_COUNT:-1}"
cmake --install "$build_dir" "${install_args[@]}"
install -Dm644 completion/conda_activate.sh "$PREFIX/etc/conda/activate.d/varigraph.sh"
