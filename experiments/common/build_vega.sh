#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
V="$HERE/../../VegaFEM/build/macos-release"
cd "$V"
/usr/bin/c++ -O3 -DNDEBUG -std=gnu++17 -arch x86_64 -DUSE_MKL_SPARSE_BLAS=0 -DVEGAFEM_USE_TBB -I"$V/include" "$HERE/vega_unified.cpp" -o "$HERE/vega_unified" -Wl,-rpath,/usr/local/lib libvegafem.a -framework Accelerate -framework OpenGL /usr/local/lib/libtbb.12.17.dylib /usr/local/lib/libtbbmalloc.2.17.dylib /usr/local/Cellar/arpack/3.9.1_1/lib/libarpack.dylib lib/libpredicates.a /usr/local/lib/libgmpxx.dylib /usr/local/lib/libmpfr.dylib /usr/local/lib/libgmp.dylib
