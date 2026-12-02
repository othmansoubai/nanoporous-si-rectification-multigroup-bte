#!/bin/bash
# ------------------------------------------------------------------------------------------
# run_p6_aws_arrange.sh -- Paper 6: pore arrangements (p6_arrange.py VERSION 2), on ONE AWS instance.
#                          REPLACES the version-1 script (md5 233a00d1, never run).
#
# Run it INSIDE the p6_tempmap folder (your p6_tempmap_ready.zip, unzipped), after unzipping
# p6_groups_v2.zip and p6_arrange.zip into it:
#     PY=~/p6_env/bin/python P6_SHUTDOWN=1 nohup bash run_p6_aws_arrange.sh > run_p6_aws_arrange.out 2>&1 &
#
#   0. inputs : python, numpy, scipy, gmsh; the scripts and their md5
#   1. check  : p6_arrange.py check (frozen sources; strip geometry = frozen geometry at H = 1 on
#               G3, G5c, G6c; F0a with the strip geometry installed; material md5; gray material;
#               direction sets; every mesh accepted).      Gate: CHECK ALL PASSED
#   2. run    : p6_arrange.py run - 42 cases (stage 1), each in its own process, as many at a time as the
#               memory allows (largest first). One log per case: work/arrange/logs/<case>.txt
#   3. summary (rules T3, T4, T5, S1, ND, C; tables) and ../p6_arrange_results.zip
# Resumable: start the same command again after an interruption; finished cases are skipped.
#
# Options: P6_MEM=<GB> memory budget (default: total memory - 8 GB); P6_NPROC=<n> processes
#          (default: cores / 2); P6_SHUTDOWN=1 switches the instance off at the end (stop, not
#          terminate: the disk and the results stay).
#
# Prepared with Claude for O. Soubai, 27 November 2026. It only calls p6_arrange.py; every rule
# is in its header.
# ------------------------------------------------------------------------------------------
PY=${PY:-python3}
export MPLBACKEND=Agg OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
set -uo pipefail
cd "$(dirname "$0")"
mkdir -p logs
CPUS=$(getconf _NPROCESSORS_ONLN)
MEM=$(awk '/MemTotal/ {printf "%d", $2/1e6}' /proc/meminfo)

stop() {
  echo; echo "STOPPED: $1"; echo "Send run_p6_aws_arrange.out (and the log named above) to Claude."
  if [ "${P6_SHUTDOWN:-0}" = "1" ]; then echo "switching the instance off in 2 minutes (stop, not terminate)"; sudo shutdown -h +2; fi
  exit 1
}

echo "host $(hostname)  start $(date -u +%FT%TZ)  cpus $CPUS  memory $MEM GB"
"$PY" -c "import sys, numpy, scipy, gmsh; print('python', sys.version.split()[0], '| numpy', numpy.__version__, '| scipy', scipy.__version__, '| gmsh', gmsh.__version__)" \
    || stop "python with numpy, scipy and gmsh not found (set PY=...; see the README)"

echo; echo "===== 0. inputs ====="
md5sum p6_arrange.py p6_strip.py p6_chak.py p6_groups.py p6_fastsolve.py run_p6_aws_arrange.sh 2>&1
for f in p6_arrange.py p6_strip.py p6_chak.py p6_groups.py p6_fastsolve.py p6_tempmap.py p6_adjoint.py p6_sizemap.py \
         reference/arrange/Si_Tm300_log8.zip reference/arrange/log8_tm300_G5c_L100.json \
         reference/arrange/ref_tm300_G5c_L100_nd32.json \
         archive/G3/left_direct_mesh.npz work/meshes/design/G5c/x0.35_r0.18_mesh.npz; do
  [ -e "$f" ] || stop "missing $f (unzip p6_tempmap_ready.zip, then p6_groups_v2.zip and p6_arrange.zip into p6_tempmap)"
done
echo "   inputs present"
if [ "$MEM" -lt 110 ]; then
  stop "this machine has $MEM GB of memory; the largest case needs about 90 GB (use r7i.4xlarge or larger)"
fi

echo; echo "===== 1. check ====="
"$PY" -u p6_arrange.py check > logs/arrange_check.txt 2>&1
grep -E "PASS|FAIL" logs/arrange_check.txt
grep -q "CHECK ALL PASSED" logs/arrange_check.txt || stop "p6_arrange check failed (logs/arrange_check.txt)"
echo "   CHECK ALL PASSED"

echo; echo "===== 2. run ====="
BUDGET=${P6_MEM:-$((MEM - 8))}
NPROC=${P6_NPROC:-$((CPUS / 2))}
"$PY" -u p6_arrange.py run --mem-gb "$BUDGET" --procs "$NPROC" --threads 2 2>&1 | tee logs/arrange_run.txt
if grep -q "Traceback" logs/arrange_run.txt; then stop "the run itself failed (logs/arrange_run.txt)"; fi
grep -q "RUN DONE: 0 failed" logs/arrange_run.txt || {
  rm -f ../p6_arrange_partial.zip
  zip -q -r ../p6_arrange_partial.zip work/arrange/*.json work/arrange/logs logs/arrange_* run_p6_aws_arrange.out 2>/dev/null
  stop "some cases failed (see the FAILED lines and their logs; partial results in ../p6_arrange_partial.zip). Run the same command again to retry only those"
}

echo; echo "===== 3. summary ====="
"$PY" -u p6_arrange.py summary > logs/arrange_summary.txt 2>&1
cat logs/arrange_summary.txt
rm -f ../p6_arrange_results.zip
zip -q -r ../p6_arrange_results.zip work/arrange/*.json work/arrange/logs work/arrange/fields \
    arrange_summary.json table_arrange.csv logs/arrange_* run_p6_aws_arrange.out 2>/dev/null
ls -la ../p6_arrange_results.zip
echo "P6 ARRANGE RUN COMPLETE  end $(date -u +%FT%TZ)"
if [ "${P6_SHUTDOWN:-0}" = "1" ]; then
  echo "switching the instance off in 2 minutes (stop, not terminate: the disk and the results stay)"
  sudo shutdown -h +2
fi
exit 0
