#!/bin/bash
# Build and time both symbolic paths on 28 ranks of one node. Submit from the repository root.
#SBATCH -p gr10353b
#SBATCH -t 00:10:00
#SBATCH -J ora-f-bench
#SBATCH --rsc p=28:t=1:c=2
#SBATCH -o /LARGE0/gr10353/suzuyu/ora-f/%j.out
#SBATCH -e /LARGE0/gr10353/suzuyu/ora-f/%j.err
set -eo pipefail
. /usr/share/Modules/init/bash
module purge
module load PrgEnvIntel/2025
set -u

build=${LARGEDIR:?}/ora-f/${SLURM_JOB_ID:?}/build
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "${SLURM_SUBMIT_DIR:?}"
cmake --preset intel-llvm-release -B "$build" > /dev/null
cmake --build "$build" --target bench_ora -j4 > /dev/null
# Optional: another bench executable to time in the same allocation.
for bench in ${ORA_BENCH_EXTRA:-} "$build/bench_ora"; do
  timeout 180 srun -n 28 "$bench" 200 24 120 7 4
done
