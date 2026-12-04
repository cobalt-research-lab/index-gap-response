#!/bin/bash
# BSE static eps_inf (TB09 bands, c fixed at c0 from the A-36 run) for 5-10 small crystals at -2, 0, +2 % hydrostatic.
#SBATCH --job-name=a36-bse
#SBATCH --array=1-10%5
#SBATCH --nodes=1 --ntasks=${NTASKS:-64} --cpus-per-task=1 --mem=0
#SBATCH --time=48:00:00
#SBATCH --output=logs/a36-bse-%A_%a.out
#SBATCH --partition=${PARTITION:-standard}
#SBATCH --account=${ACCOUNT:-CHANGE_ME}
source hpc/common_slurm.sh
JID=$(sed -n "${SLURM_ARRAY_TASK_ID}p" ${LIST:-hpc/lists/bse_subset.txt})
srun gpaw python hpc/bse_eps.py $JID ${STRAINS:-"-2 0 2"}
