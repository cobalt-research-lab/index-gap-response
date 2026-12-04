#!/bin/bash
# Resume the frozen A-36 series (same design, same sample_A36.csv, same reserve order) on one node from the
# checkpoints in results/revision/strain/runs/: complete, excluded and finished states are reused, not recomputed.
# The driver also runs the 15-crystal local-field benchmark at the end.
#SBATCH --job-name=a36-resume
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=${NCORES:-64} --mem=0
#SBATCH --time=48:00:00
#SBATCH --output=logs/a36-resume-%j.out
#SBATCH --partition=${PARTITION:-standard}
#SBATCH --account=${ACCOUNT:-CHANGE_ME}
source hpc/common_slurm.sh
sed -i "s#^PY = .*#PY = '$A36_ENV/bin/python'#" scripts/strain/driver.py     # HPC interpreter
python scripts/strain/driver.py --ncores ${SLURM_CPUS_PER_TASK:-64}
python scripts/strain/analyze.py && python scripts/strain/figures.py
