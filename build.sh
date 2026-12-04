#!/bin/bash
set -e

cmake -DCMAKE_INSTALL_PREFIX="$PREFIX" .
make install -j${CPU_COUNT}
install -Dm644 completion/conda_activate.sh "$PREFIX/etc/conda/activate.d/varigraph.sh"
