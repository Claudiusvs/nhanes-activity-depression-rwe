#!/usr/bin/env bash
# Downloads the NHANES teaching data set (R package NHANES, R. Pruim, GPL >= 2)
set -euo pipefail
mkdir -p data
curl -sSL -o data/NHANES.rda https://raw.githubusercontent.com/cran/NHANES/master/data/NHANES.rda
echo "Saved data/NHANES.rda"
