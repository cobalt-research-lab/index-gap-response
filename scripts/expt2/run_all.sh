#!/bin/sh
# A-38 pipeline (post-review experimental expansion). Max 1-2 cores. From any directory.
set -e
cd "$(dirname "$0")/../.."
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
PY=".venv/bin/python -I"
# sources: sh scripts/expt2/fetch_sources.sh (A-38) and sh scripts/fetch_data.sh (RII, JARVIS, Matbench)
$PY scripts/expt2/jarvis_ground_states.py
A38_MODE=asfrozen $PY scripts/expt2/build_dataset.py > results/revision/experiment/build_asfrozen_stdout.txt
A38_MODE=A38a $PY scripts/expt2/build_dataset.py > results/revision/experiment/build_stdout.txt
$PY scripts/expt2/analyse.py > results/revision/experiment/analysis_stdout.txt
$PY scripts/expt2/figures.py
