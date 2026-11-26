#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")/.."
python3 tools/prepare_linux_source.py
cd rebuild_source_linux/src
make -j1 FC="${MPIFC:-mpifort}" FFLAGS="${FFLAGS:--O3 -cpp -ffree-line-length-0 -fcray-pointer}" LIBS="${LIBS:--llapack -lblas}"
echo 'Independent Linux build only; target-MPI physics/precision checks remain required. Frozen bin/ is unchanged.'
