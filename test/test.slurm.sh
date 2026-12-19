#!/bin/bash
#SBATCH -p gr10353b
#SBATCH -t 00:10:00
#SBATCH -J ora-f
#SBATCH --rsc p=4:t=1:c=1
#SBATCH -o /LARGE0/gr10353/suzuyu/ora-f/%j.out
#SBATCH -e /LARGE0/gr10353/suzuyu/ora-f/%j.err
set -eo pipefail
. /usr/share/Modules/init/bash
module purge
module load PrgEnvIntel/2025
set -u
# ORA_CMAKE_ARGS: extra configure options, e.g. "-DORA_NONTEMPORAL=ON -DCMAKE_C_COMPILER=icx".

repo=${SLURM_SUBMIT_DIR:?}
root=${LARGEDIR:?}/ora-f/${SLURM_JOB_ID:?}
mkdir -p "$root"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$repo"
for preset in intel-llvm-debug intel-llvm-release; do
  build="$root/build/$preset"
  cmake --preset "$preset" -B "$build" ${ORA_CMAKE_ARGS:-} -DMPIEXEC_EXECUTABLE="$(command -v srun)" -DMPIEXEC_NUMPROC_FLAG=-n \
    > "$root/configure-$preset.log" 2>&1
  cmake --build "$build" -j4 > "$root/build-$preset.log" 2>&1
  ctest --test-dir "$build" -V | tee "$root/test-$preset.log"
done

cmake --install "$build" --prefix "$root/install" > "$root/install.log"
mkdir -p "$root/consumer"
cat > "$root/consumer/CMakeLists.txt" <<'CMAKE'
cmake_minimum_required(VERSION 3.24)
project(ora_f_consumer LANGUAGES Fortran)
find_package(ora-f CONFIG REQUIRED)
add_executable(installed_ora "${ORA_SOURCE}/test/test_ora.f90")
target_link_libraries(installed_ora PRIVATE ora-f::ora-f)

if(MPM_SOURCE)
  set(BUILD_TESTING OFF)
  set(MPM_ENABLE_PPOHSOL ON)
  add_subdirectory("${MPM_SOURCE}/src/linsolve" mpm-linsolve)
  add_executable(compare_mpm "${ORA_SOURCE}/test/compare_mpm.f90"
    "${MPM_SOURCE}/src/linsolve/common/example.F90")
  target_link_libraries(compare_mpm PRIVATE linsolve ora-f::ora-f)
endif()
CMAKE

mpm_args=()
if [[ -n ${MPM_SOURCE:-} ]]; then
  mpm_args=(-DMPM_SOURCE="$MPM_SOURCE"
    -Dppohsol_DIR="${ppohsol_DIR:-$MPM_SOURCE/install/ppohsol-reuse-vec/lib64/cmake/ppohsol}"
    -DMETIS_ROOT="${METIS_ROOT:-$HOME/.local/opt/intel/metis-5.2.1}"
    -DMETIS_GKLIB_LIBRARY="${METIS_GKLIB_LIBRARY:-$HOME/.local/opt/intel/gklib-0.0.1/lib64/libGKlib.a}")
fi
consumer="$root/build/consumer"
cmake -S "$root/consumer" -B "$consumer" -G 'Unix Makefiles' \
  -DCMAKE_Fortran_COMPILER=mpiifx -DCMAKE_BUILD_TYPE=Release -DCMAKE_Fortran_FLAGS='-fp-model precise' \
  -DCMAKE_PREFIX_PATH="$root/install" -DORA_SOURCE="$repo" \
  > "$root/configure-consumer.log" 2>&1
cmake --build "$consumer" -j4 > "$root/build-consumer.log" 2>&1
timeout 120 srun -n 4 "$consumer/installed_ora" | tee "$root/test-installed.log"
echo 'PASS installed package: find_package(ora-f) and four-rank test'
if [[ -n ${MPM_SOURCE:-} ]]; then
  cmake -S "$root/consumer" -B "$consumer" "${mpm_args[@]}" > "$root/configure-mpm.log" 2>&1
  cmake --build "$consumer" --target compare_mpm -j4 > "$root/build-mpm.log" 2>&1
  timeout 120 srun -n 4 "$consumer/compare_mpm" | tee "$root/test-mpm.log"
fi
