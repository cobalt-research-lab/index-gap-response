# Sourced by every job script. Override any variable with sbatch --export or env.
: ${PROJECT:=$HOME/commsmat-research}      # copy of the project (scripts/strain, results/revision/strain/inputs)
: ${A36_PREFIX:=$HOME/gpaw-a36}
source $A36_PREFIX/activate_a36.sh; source $A36_ENV/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
cd $PROJECT
