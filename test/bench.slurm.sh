#!/bin/bash
# Build and time both symbolic paths on 28 ranks of one node. The whole node (112 cores) is requested so
# that no other job shares its memory bandwidth. Submit from the repository root.
#SBATCH -p gr10353b
#SBATCH -t 00:10:00
#SBATCH -J ora-f-bench
#SBATCH --rsc p=28:t=1:c=4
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
# ORA_CMAKE_ARGS: extra configure options, e.g. "-DORA_NONTEMPORAL=ON -DCMAKE_C_COMPILER=icx".
cmake --preset intel-llvm-release -B "$build" ${ORA_CMAKE_ARGS:-} > /dev/null
cmake --build "$build" --target bench_ora -j4 > /dev/null
# Optional: another bench executable to time in the same allocation.
# ORA_BENCH_ARGS: bench arguments, e.g. "200 24 120 7 4 component".
for bench in ${ORA_BENCH_EXTRA:-} "$build/bench_ora"; do
  timeout 180 srun -n 28 "$bench" ${ORA_BENCH_ARGS:-200 24 120 7 4}
done
