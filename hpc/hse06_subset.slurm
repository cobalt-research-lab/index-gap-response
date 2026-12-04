#!/bin/bash
# HSE06 gaps for a 10-20 crystal subset at -2, 0, +2 % hydrostatic (MPI GPAW, PW mode). GPAW cannot compute optics
# from hybrid orbitals; the plan is HSE06 gaps + scissor (eshift) on the PBE/TB09 IPA spectra, or VASP if licensed.
#SBATCH --job-name=a36-hse
#SBATCH --array=1-20%10
#SBATCH --nodes=1 --ntasks=${NTASKS:-32} --cpus-per-task=1 --mem=0
#SBATCH --time=48:00:00
#SBATCH --output=logs/a36-hse-%A_%a.out
#SBATCH --partition=${PARTITION:-standard}
#SBATCH --account=${ACCOUNT:-CHANGE_ME}
source hpc/common_slurm.sh
JID=$(sed -n "${SLURM_ARRAY_TASK_ID}p" ${LIST:-hpc/lists/hse_subset.txt})
srun gpaw python hpc/hse06_gap.py $JID ${STRAINS:-"-2 0 2"}
