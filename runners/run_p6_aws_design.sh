#!/bin/bash
# ------------------------------------------------------------------------------------------
# run_p6_aws_design.sh -- Paper 6: design scan (Section 4.6) and density maps (Section 4.3)
#                         with the converged spectrum, on the SAME AWS instance, after
#                         run_p6_aws.sh.
#
# Start it inside ~/p6_tempmap at any time, even while run_p6_aws.sh is still running:
#     PY=~/p6_env/bin/python P6_SHUTDOWN=1 nohup bash run_p6_aws_design.sh > run_p6_aws_design.out 2>&1 &
#
#   0. wait   : if run_p6_aws.sh is running, wait until it ends; then cancel the switch-off it
#               schedules (2 minutes after its end), so this script can use the instance
#   1. check  : run_p6_aws.sh must have ended with P6 AWS RUN COMPLETE; p6_specdesign check
#               (fast-solver machine check, grouping of rule NB, materials, meshes) must PASS
#   2. scan   : 35 designs x L = 30, 100 nm x (four groups, converged), G6c sizing
#   3. verify : G7c at the three best designs and the reference design, both groupings
#   4. maps   : density maps at L = 100 nm (reference design and centred control)
#   5. summary and ../p6_specdesign_results.zip; then switch-off if P6_SHUTDOWN=1
# Resumable: start it again after an interruption; finished cases are skipped.
# Prepared with Claude for O. Soubai, 23 November 2026.
# ------------------------------------------------------------------------------------------
PY=${PY:-python3}
export MPLBACKEND=Agg OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
set -uo pipefail
cd "$(dirname "$0")"
mkdir -p logs
CPUS=$(getconf _NPROCESSORS_ONLN)
MEM=$(awk '/MemTotal/ {printf "%d", $2/1e6}' /proc/meminfo)
stop() { echo; echo "STOPPED: $1"; echo "Send run_p6_aws_design.out (and the log named above) to Claude."; exit 1; }
nproc_for() {
  local need=$1 n c
  n=$(( (MEM - 4) / need )); c=$(( CPUS / 2 ))
  [ "$c" -lt "$n" ] && n=$c
  [ "$n" -lt 1 ] && n=1
  echo "${P6_NPROC:-$n}"
}
run_parts() {
  local n=$1 prefix=$2 i pids=()
  shift 2
  for (( i = 1; i <= n; i++ )); do
    "$PY" -u "$@" --part "$i/$n" > "logs/${prefix}_$i.txt" 2>&1 &
    pids+=($!)
  done
  wait "${pids[@]}"
  for (( i = 1; i <= n; i++ )); do
    echo "   part $i: $(grep -c ' R [+-]' logs/${prefix}_$i.txt) cases solved, $(grep -c 'NOT CONVERGED' logs/${prefix}_$i.txt) not converged, $(grep -c 'Traceback' logs/${prefix}_$i.txt) errors"
  done
  if grep -q 'Traceback' logs/${prefix}_*.txt; then stop "an error in logs/${prefix}_*.txt"; fi
}

echo "host $(hostname)  start $(date -u +%FT%TZ)  cpus $CPUS  memory $MEM GB"
md5sum p6_specdesign.py run_p6_aws_design.sh

echo; echo "===== 0. wait for run_p6_aws.sh ====="
if pgrep -f "bash run_p6_aws.sh" > /dev/null; then
  echo "   run_p6_aws.sh is running: waiting (checked every 20 s) ..."
  while pgrep -f "bash run_p6_aws.sh" > /dev/null; do sleep 20; done
  echo "   it ended at $(date -u +%FT%TZ)"
fi
sudo shutdown -c 2> /dev/null && echo "   switch-off scheduled by run_p6_aws.sh cancelled" || echo "   no switch-off to cancel"

echo; echo "===== 1. check ====="
grep -q "P6 AWS RUN COMPLETE" run_p6_aws.out 2> /dev/null || stop "run_p6_aws.sh has not completed (see run_p6_aws.out)"
"$PY" -u p6_specdesign.py check > logs/aws_design_check.txt 2>&1
grep -E "PASS|FAIL|C1" logs/aws_design_check.txt
grep -q "CHECK ALL PASSED" logs/aws_design_check.txt || stop "p6_specdesign check failed (logs/aws_design_check.txt)"

echo; echo "===== 2. scan: 140 runs ====="
N=$(nproc_for 7); echo "   $N processes"
run_parts "$N" aws_design_scan p6_specdesign.py run --stage scan

echo; echo "===== 3. verify (G7c) ====="
N=$(nproc_for 14); echo "   $N processes"
run_parts "$N" aws_design_verify p6_specdesign.py run --stage verify

echo; echo "===== 4. density maps ====="
"$PY" -u p6_specdesign.py run --stage maps > logs/aws_design_maps.txt 2>&1 || stop "maps failed (logs/aws_design_maps.txt)"
cat logs/aws_design_maps.txt

echo; echo "===== 5. summary ====="
"$PY" p6_specdesign.py summary > logs/aws_design_summary.txt 2>&1
cat logs/aws_design_summary.txt
rm -f ../p6_specdesign_results.zip
zip -q -r ../p6_specdesign_results.zip work/specdesign logs/aws_design_* run_p6_aws_design.out 2>/dev/null
ls -la ../p6_specdesign_results.zip
echo "P6 DESIGN RUN COMPLETE  end $(date -u +%FT%TZ)"
if [ "${P6_SHUTDOWN:-0}" = "1" ]; then
  echo "switching the instance off in 2 minutes (stop, not terminate)"
  sudo shutdown -h +2
fi
exit 0
