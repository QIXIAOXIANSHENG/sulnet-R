#!/bin/bash
## Run an R script on the login node with the job environment.
module load stack/2022.2 >/dev/null 2>&1
module load cmake/3.25.0_gcc-9.5.0 >/dev/null 2>&1
module load r/4.2.2_gcc-9.5.0 >/dev/null 2>&1
export R_LIBS=/old_Users/zchen190/sulnet/linear_sensitivity/Rlib
cd /old_Users/zchen190/sulnet/true_data || exit 1
Rscript "$@"
