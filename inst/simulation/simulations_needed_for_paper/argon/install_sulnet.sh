#!/bin/bash
## Install the sulnet version used by the paper simulations into a private
## library, leaving the user library untouched.  Run with `bash -l` so that the
## module command is available:  bash -l install_sulnet.sh <tarball>
module load stack/2022.2
module load r/4.2.2_gcc-9.5.0
ROOT=$HOME/sulnet/paper_sims
TARBALL=${1:-$ROOT/src/sulnet_0.5.2_4a46968.tar.gz}
mkdir -p "$ROOT/Rlib"
export R_LIBS="$ROOT/Rlib:$HOME/R/x86_64-pc-linux-gnu-library/4.2"
R CMD INSTALL -l "$ROOT/Rlib" "$TARBALL"
Rscript -e 'for (p in c("sulnet", "glmnet", "uniLasso", "MASS", "Matrix")) cat(p, as.character(packageVersion(p)), find.package(p), "\n"); cat(R.version.string, "\n")'
