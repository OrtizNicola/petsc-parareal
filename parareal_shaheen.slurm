#!/bin/bash
#SBATCH --job-name=parareal
#SBATCH --account=s10004
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=64
#SBATCH --hint=nomultithread
#SBATCH --time=00:20:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

# Submit from the project directory (e.g. /scratch/$USER/parareal) after `mkdir -p logs`.
cd "$SLURM_SUBMIT_DIR"

# Same environment that was used to build ex54 and xbraid_heat
module load cray-petsc cray-python
export MPIEXEC=srun

for np in 4 16 64; do
  ./compare.sh $np -n 999 -m 20 -tf 0.5 > logs/compare_np$np.txt
done
