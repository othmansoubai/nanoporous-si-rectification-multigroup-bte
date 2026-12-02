#!/bin/bash
# ------------------------------------------------------------------------------------------
# run_p6_aws_angular.sh -- Paper 6: angular convergence (8, 16, 32 and 64 directions) with the
#                          converged spectrum, on ONE AWS instance.
#
# Run it INSIDE the p6_tempmap folder (your p6_tempmap_ready.zip, unzipped), after unzipping
# p6_groups_v2.zip and p6_angular.zip into it:
#     PY=~/p6_env/bin/python P6_SHUTDOWN=1 nohup bash run_p6_aws_angular.sh > run_p6_aws_angular.out 2>&1 &
#
#   0. inputs : python, numpy, scipy, gmsh; the scripts and their md5
#   1. check  : p6_angular.py check (frozen sources, fast solver on G3 with 8 directions, md5 of
#               the materials and archived results, G6c mesh = the production mesh, direction
#               sets, Jacobian and energy balance with 16, 32 and 64 directions).
#               Gate: CHECK ALL PASSED
#   2. runs   : p6_angular.py pool - the 42 runs, each in its own process, as many at a time as
#               the memory allows (largest first; per-run memory estimates in p6_angular.py,
#               MEM_GB). One log per run: logs/angular_<run>.txt
#   3. summary (rules A0, A3, A4, ND) and ../p6_angular_results.zip
# Every gate stops the run if it fails. Resumable: start the same command again after an
# interruption; finished runs are skipped.
#
# Options: P6_MEM=<GB> memory budget of the pool (default: total memory - 4 GB);
#          P6_NPROC=<n> largest number of processes (default: cores / 2);
#          P6_SHUTDOWN=1 switches the instance off at the end (stop, not terminate: the disk and
#          the results stay).
#
# Prepared with Claude for O. Soubai, 25-26 November 2026. It only calls p6_angular.py; every
# rule is in its header.
# ------------------------------------------------------------------------------------------
PY=${PY:-python3}
export MPLBACKEND=Agg OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
set -uo pipefail
cd "$(dirname "$0")"
mkdir -p logs
CPUS=$(getconf _NPROCESSORS_ONLN)
MEM=$(awk '/MemTotal/ {printf "%d", $2/1e6}' /proc/meminfo)

stop() {                              # message, and (with P6_SHUTDOWN=1) switch off so nothing is billed
  echo; echo "STOPPED: $1"; echo "Send run_p6_aws_angular.out (and the log named above) to Claude."
  if [ "${P6_SHUTDOWN:-0}" = "1" ]; then echo "switching the instance off in 2 minutes (stop, not terminate)"; sudo shutdown -h +2; fi
  exit 1
}

echo "host $(hostname)  start $(date -u +%FT%TZ)  cpus $CPUS  memory $MEM GB"
"$PY" -c "import sys, numpy, scipy, gmsh; print('python', sys.version.split()[0], '| numpy', numpy.__version__, '| scipy', scipy.__version__, '| gmsh', gmsh.__version__)" \
    || stop "python with numpy, scipy and gmsh not found (set PY=...; see the README)"

echo; echo "===== 0. inputs ====="
md5sum p6_angular.py p6_groups.py p6_fastsolve.py run_p6_aws_angular.sh 2>&1
for f in p6_angular.py p6_groups.py p6_fastsolve.py p6_tempmap.py p6_adjoint.py p6_sizemap.py \
         reference/angular/Si_Tm300_log8.zip archive/G3/left_direct_mesh.npz \
         work/meshes/design/G5c/x0.35_r0.18_mesh.npz work/meshes/design/G6c/x0.35_r0.18_mesh.npz; do
  [ -e "$f" ] || stop "missing $f (unzip p6_tempmap_ready.zip, then p6_groups_v2.zip and p6_angular.zip into p6_tempmap)"
done
echo "   inputs present"
if [ "$MEM" -lt 40 ]; then
  stop "this machine has $MEM GB of memory; the largest run needs about 37 GB (use r7i.2xlarge or larger)"
fi

echo; echo "===== 1. check ====="
"$PY" -u p6_angular.py check > logs/angular_check.txt 2>&1
grep -E "PASS|FAIL" logs/angular_check.txt
grep -q "CHECK ALL PASSED" logs/angular_check.txt || stop "p6_angular check failed (logs/angular_check.txt)"
echo "   CHECK ALL PASSED"

echo; echo "===== 2. runs (pool) ====="
POOL_ARGS=()
[ -n "${P6_MEM:-}" ] && POOL_ARGS+=(--mem "$P6_MEM")
[ -n "${P6_NPROC:-}" ] && POOL_ARGS+=(--procs "$P6_NPROC")
"$PY" -u p6_angular.py pool ${POOL_ARGS[@]+"${POOL_ARGS[@]}"} 2>&1 | tee logs/angular_pool.txt
if grep -q "Traceback" logs/angular_pool.txt; then stop "the pool itself failed (logs/angular_pool.txt)"; fi
grep -q "POOL DONE: 0 failed" logs/angular_pool.txt || {
  rm -f ../p6_angular_partial.zip
  zip -q -r ../p6_angular_partial.zip work/angular logs/angular_* run_p6_aws_angular.out 2>/dev/null
  stop "some runs failed (see the FAILED lines above and their logs; partial results in ../p6_angular_partial.zip). Run the same command again to retry only those; if a run was killed for memory, add P6_NPROC=1"
}

echo; echo "===== 3. summary ====="
"$PY" -u p6_angular.py summary > logs/angular_summary.txt 2>&1
cat logs/angular_summary.txt
rm -f ../p6_angular_results.zip
zip -q -r ../p6_angular_results.zip work/angular logs/angular_* run_p6_aws_angular.out 2>/dev/null
ls -la ../p6_angular_results.zip
echo "P6 ANGULAR RUN COMPLETE  end $(date -u +%FT%TZ)"
if [ "${P6_SHUTDOWN:-0}" = "1" ]; then
  echo "switching the instance off in 2 minutes (stop, not terminate: the disk and the results stay)"
  sudo shutdown -h +2
fi
exit 0
