#!/bin/bash -l
## Install sulnet 0.5.2 (default prior.anchor = "max" for the lasso and enet
## priors) into the private library Rlib052 of the prior-settings run; the
## 0.5.1 library Rlib of the main run is kept.
module load stack/2022.2 >/dev/null 2>&1
module load r/4.2.2_gcc-9.5.0 >/dev/null 2>&1
cd ~/sulnet/linear_tuned_rerun || exit 1
mkdir -p Rlib052 stdout stderr
R CMD INSTALL -l Rlib052 sulnet_0.5.2.tar.gz 2>&1 | tail -4
export R_LIBS=/old_Users/zchen190/sulnet/linear_tuned_rerun/Rlib052
Rscript -e 'for (p in c("sulnet","glmnet","uniLasso","MASS")) { v <- tryCatch(as.character(packageVersion(p)), error = function(e) "MISSING"); cat(p, v, tryCatch(find.package(p), error = function(e) ""), "\n") }; cat(R.version.string, "\n")'
