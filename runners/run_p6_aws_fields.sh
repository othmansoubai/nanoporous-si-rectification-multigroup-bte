#!/bin/bash
# ------------------------------------------------------------------------------------------
# run_p6_aws_fields.sh -- Paper 6: temperature and heat-flux fields (p6_fields.py), on the SAME
#                         AWS instance as the angular run, after it.
#
# Start it inside ~/p6_tempmap (after unzipping p6_fields.zip there):
#     PY=~/p6_env/bin/python P6_SHUTDOWN=1 nohup bash run_p6_aws_fields.sh > run_p6_aws_fields.out 2>&1 &
#
#   0. wait   : if run_p6_aws_angular.sh is still running, wait until it ends; then cancel the
#               switch-off it schedules, so this script can use the instance. The angular run
#               must have ended with P6 ANGULAR RUN COMPLETE.
#   1. check  : p6_fields.py check (gate: CHECK ALL PASSED)
#   2. runs   : the three cases at the same time (30_8, 100_8 ~12 min; 100_32 ~1 h; ~36 GB together)
#   3. summary and ../p6_fields_results.zip; then switch-off if P6_SHUTDOWN=1 (also if a gate fails)
# Resumable: start it again after an interruption; finished cases are skipped.
# Prepared with Claude for O. Soubai, 26 November 2026.
# ------------------------------------------------------------------------------------------
PY=${PY:-python3}
export MPLBACKEND=Agg OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
set -uo pipefail
cd "$(dirname "$0")"
mkdir -p logs
stop() {
  echo; echo "STOPPED: $1"; echo "Send run_p6_aws_fields.out (and the log named above) to Claude."
  if [ "${P6_SHUTDOWN:-0}" = "1" ]; then echo "switching the instance off in 2 minutes (stop, not terminate)"; sudo shutdown -h +2; fi
  exit 1
}

echo "host $(hostname)  start $(date -u +%FT%TZ)"
md5sum p6_fields.py run_p6_aws_fields.sh p6_angular.py

echo; echo "===== 0. the angular run ====="
if pgrep -f "bash run_p6_aws_angular.sh" > /dev/null; then
  echo "   run_p6_aws_angular.sh is running: waiting (checked every 30 s) ..."
  while pgrep -f "bash run_p6_aws_angular.sh" > /dev/null; do sleep 30; done
  echo "   it ended at $(date -u +%FT%TZ)"
fi
sudo shutdown -c 2> /dev/null && echo "   switch-off scheduled by the angular run cancelled" || echo "   no switch-off to cancel"
grep -q "P6 ANGULAR RUN COMPLETE" run_p6_aws_angular.out 2>/dev/null \
  && echo "   angular run complete; its results: ../p6_angular_results.zip" \
  || echo "   NOTE: the angular run did not complete (the fields run does not depend on it; F1 of case 100_32 may be skipped)"

echo; echo "===== 1. check ====="
"$PY" -u p6_fields.py check 2>&1 | tee logs/fields_check.txt
grep -q "CHECK ALL PASSED" logs/fields_check.txt || stop "p6_fields check failed (logs/fields_check.txt)"

echo; echo "===== 2. runs (three at the same time) ====="
pids=()
for c in 30_8 100_8 100_32; do
  "$PY" -u p6_fields.py run --case "$c" > "logs/fields_$c.txt" 2>&1 &
  pids+=($!)
  echo "   started $c  ($(date -u +%T))"
done
wait "${pids[@]}"
for c in 30_8 100_8 100_32; do
  echo "   $(grep -E '^[0-9_]+: (L =|done)' logs/fields_$c.txt || echo "$c: no result")"
  grep -q "RUN DONE" "logs/fields_$c.txt" || stop "case $c did not finish (logs/fields_$c.txt)"
done

echo; echo "===== 3. summary ====="
"$PY" -u p6_fields.py summary 2>&1 | tee logs/fields_summary.txt
rm -f ../p6_fields_results.zip
zip -q -r ../p6_fields_results.zip work/fields logs/fields_* run_p6_aws_fields.out 2>/dev/null
ls -la ../p6_fields_results.zip
echo "P6 FIELDS RUN COMPLETE  end $(date -u +%FT%TZ)"
if [ "${P6_SHUTDOWN:-0}" = "1" ]; then
  echo "switching the instance off in 2 minutes (stop, not terminate: the disk and the results stay)"
  sudo shutdown -h +2
fi
exit 0
