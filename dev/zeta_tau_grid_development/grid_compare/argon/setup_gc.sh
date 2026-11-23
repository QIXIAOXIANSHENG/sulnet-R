#!/bin/bash -l
## Compile the stand-alone solver on an Argon login node (run with bash -l).
set -eu
module load stack/2022.2
module load cmake/3.25.0_gcc-9.5.0
module load r/4.2.2_gcc-9.5.0
ROOT=/old_Users/zchen190/sulnet/zt_grid_compare
mkdir -p "$ROOT/build" "$ROOT/stdout" "$ROOT/stderr" "$ROOT/results"
cp "$ROOT/zt_cd.c" "$ROOT/build/"
cd "$ROOT/build"
R CMD SHLIB zt_cd.c
ls -l "$ROOT/build"
