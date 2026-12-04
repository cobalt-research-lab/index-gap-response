#!/bin/bash
# 100-crystal extension of A-36 (same frozen settings). One array task = one crystal, all 12 states, serial GPAW.
# Make the list first:  python scripts/strain/select_crystals.py --natmax ${NATMAX:-6}  (then take the next 100 by
# group rank from sample_A36.csv reserves, or re-run the selection with TARGET 60/40 in a new amendment), one JVASP ID
# per line in hpc/lists/extension_100.txt.
#SBATCH --job-name=a36-strain
#SBATCH --array=1-100%50
#SBATCH --ntasks=1 --cpus-per-task=1 --mem-per-cpu=4G
#SBATCH --time=24:00:00
#SBATCH --output=logs/a36-strain-%A_%a.out
#SBATCH --partition=${PARTITION:-standard}
#SBATCH --account=${ACCOUNT:-CHANGE_ME}
source hpc/common_slurm.sh
LIST=${LIST:-hpc/lists/extension_100.txt}
JID=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $LIST)
python scripts/strain/run_crystal.py $JID --outdir ${OUTDIR:-results/revision/strain/runs_hpc}
