#!/bin/bash -l
## Install sulnet 0.5.1 (commit af09cf9) into the private library of this run.
module load stack/2022.2 >/dev/null 2>&1
module load r/4.2.2_gcc-9.5.0 >/dev/null 2>&1
cd ~/sulnet/linear_tuned_rerun || exit 1
mkdir -p Rlib stdout stderr
R CMD INSTALL -l Rlib sulnet_0.5.1.tar.gz 2>&1 | tail -4
export R_LIBS=/old_Users/zchen190/sulnet/linear_tuned_rerun/Rlib
Rscript -e 'for (p in c("sulnet","glmnet","uniLasso","MASS","Matrix","gridExtra","gtable")) { v <- tryCatch(as.character(packageVersion(p)), error = function(e) "MISSING"); cat(p, v, tryCatch(find.package(p), error = function(e) ""), "\n") }; cat(R.version.string, "\n")'
