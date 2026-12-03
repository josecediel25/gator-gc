#!/usr/bin/env bash
# Runs the prodigiosin example from the README. Needs DIAMOND on PATH (gator-gc --doctor checks it).
set -euo pipefail
cd "$(dirname "$0")"
pre-gator-gc -g genomes/ -o output_name_gator_databases -t 4
gator-gc -rq proteins/req.faa -op proteins/opt.faa -d output_name_gator_databases/ -o results -t 4
echo "Done. Open results/gator_neighborhoods_plots/*.html in a browser."
