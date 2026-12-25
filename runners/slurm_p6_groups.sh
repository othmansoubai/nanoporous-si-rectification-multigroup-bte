#!/bin/bash
# --------------------------------------------------------------------------------------
# Paper 6 - spectral-resolution test (p6_groups.py v2) on MARWAN.
#
# ONE job, 8 cores, 4 processes of 2 threads, 56 GB (the largest case, log16 on G6c, needs
# about 11 GB; four of them at once fit).
#
# What it does, in this order:
#   1. machine check : p6_groups.py selftest --solver-only (rules N0c-e, F0a-c) must print
#                      SELFTEST ALL PASSED  -> this machine computes the same numbers, and the
#                      fast solver equals the frozen direct solver
#   2. runs          : 108 cases (6 groupings x 9 points x G5c, G6c), four processes
#   3. summary       : rules NB, NQ, NG -> work/groups/groups_summary.json / .csv
#
# Resumable: if the job stops before the end, submit it again; finished cases are skipped.
# Nothing outside this folder is touched; no existing file is replaced.
# --------------------------------------------------------------------------------------
#SBATCH --job-name=p6_groups
#SBATCH --partition=shortq
#SBATCH --time=20:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=56G
#SBATCH --output=logs/p6_groups_%j.out
#SBATCH --error=logs/p6_groups_%j.err

# environment first (module and activate scripts may use unset variables), strict mode after
module purge
module load GCCcore/12.3.0 Python/3.11.3-GCCcore-12.3.0 libGLU/9.0.3-GCCcore-12.3.0
source ~/paper6/p6_env/bin/activate
set -uo pipefail
export MPLBACKEND=Agg OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
cd "${SLURM_SUBMIT_DIR:-$PWD}"
mkdir -p logs
echo "host $(hostname)  start $(date -u +%FT%TZ)  cpus ${SLURM_CPUS_PER_TASK:-?}"
md5sum p6_groups.py p6_fastsolve.py reference/kernel_adjoint_G5cG6c.csv
python -c "import numpy, scipy, gmsh; print('numpy', numpy.__version__, '| scipy', scipy.__version__, '| gmsh', gmsh.__version__)"

echo; echo "===== 1. machine check (must end with SELFTEST ALL PASSED) ====="
python -u p6_groups.py selftest --solver-only | tee logs/groups_selftest.txt
if ! grep -q "SELFTEST ALL PASSED" logs/groups_selftest.txt; then
  echo "STOPPED: the machine check failed. See logs/groups_selftest.txt for details."; exit 0
fi

echo; echo "===== 2. runs: 108 cases, four processes ====="
for i in 1 2 3 4; do
  python -u p6_groups.py run --part $i/4 > logs/groups_run_$i.txt 2>&1 &
done
wait
for i in 1 2 3 4; do
  echo "part $i: $(grep -c ' R [+-]' logs/groups_run_$i.txt) cases solved in this job, $(grep -c 'NOT CONVERGED' logs/groups_run_$i.txt) not converged, $(grep -c 'Error' logs/groups_run_$i.txt) errors"
done

echo; echo "===== 3. summary ====="
python p6_groups.py summary | tee logs/groups_summary.txt
echo "end $(date -u +%FT%TZ)"
exit 0
