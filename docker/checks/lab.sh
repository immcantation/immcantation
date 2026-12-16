#!/usr/bin/env bash
# Checks run inside immcantation/lab before it is published (and in PR
# builds, through docker-bake.hcl). Rendering the tutorials is separate:
# `make check-lab`.
set -eu
ls /home/magus/notebooks/*.Rmd
Rscript -e 'for (p in c("alakazam", "shazam", "tigger", "scoper", "dowser", "enchantr")) suppressPackageStartupMessages(library(p, character.only = TRUE))'
builds report | grep -Eq '^date: .+'
