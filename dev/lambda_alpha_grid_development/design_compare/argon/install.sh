#!/bin/bash -l
## Install the sulnet source of commit a50d434 (R/ and src/ unchanged in the
## working tree on 2026-12-07) into this study's private library.
module load stack/2022.2 >/dev/null 2>&1
module load r/4.2.2_gcc-9.5.0 >/dev/null 2>&1
cd ~/sulnet/la_grid_compare || exit 1
R CMD INSTALL --no-docs --no-html -l Rlib sulnet_lacmp.tar.gz 2>&1 | tail -5
R_LIBS=$HOME/sulnet/la_grid_compare/Rlib Rscript -e 'cat("sulnet", as.character(packageVersion("sulnet")), "from", find.package("sulnet"), "\n")'
