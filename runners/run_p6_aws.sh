#!/bin/bash
# ------------------------------------------------------------------------------------------
# run_p6_aws.sh -- Paper 6: the whole spectral-resolution work on ONE Linux machine (AWS),
#                  without Colab and without MARWAN.
#
# Run it INSIDE the p6_tempmap folder (your p6_tempmap_ready.zip, unzipped), after unzipping
# p6_groups_v2.zip and p6_specmap.zip into it:
#     PY=~/p6_env/bin/python nohup bash run_p6_aws.sh > run_p6_aws.out 2>&1 &
#
# Stages (each gate stops the run if it fails; everything is resumable: run the same command
# again after an interruption, finished work is skipped):
#   0. inputs   : the scripts of both packages, the kernel table, the four-group materials, the
#                 phase A results, the three Stage 0 meshes (G7c content hash adeee36c...)
#   1. AlmaBTE  : the 27 mode tables (p6_alma.py all --no-apt, the 12 November chain; about
#                 1 h). Gate: ALMA CHAIN COMPLETE (A1 and A2 PASS: the five 250-350 K tables are
#                 byte-identical to Phase 15). Skipped if the tables exist and A2 passes.
#   2. groups   : p6_groups.py selftest (gate: SELFTEST ALL PASSED), materials (150/300/700 K),
#                 the log8/log16 materials of all 12 T_m (p6_specmap.py materials), spectral map
#   3. groups   : the 108 runs (6 groupings x 9 points x G5c, G6c) and the summary (rule NB
#                 chooses the converged grouping) -> safety zip ../p6_groups_results.zip
#   4. specmap  : check (gate: CHECK ALL PASSED), map, peak (G7c), bias, summary
#                 -> safety zip ../p6_specmap_results.zip
#   5. final zip ../p6_aws_results.zip (everything Claude needs)
#
# Processes: 2 threads each; their number is chosen from the cores and the memory per stage
# (estimated memory per case: groups runs 12 GB, map 7 GB (log8) / 12 GB (log16), G7c 13 GB
# (log8) / 24 GB (log16)). Set P6_NPROC=n to force n. Set P6_SHUTDOWN=1 to switch the instance
# off (stop, not terminate) at the end, so it costs nothing until you download the results.
#
# Prepared with Claude for O. Soubai, 23 November 2026. It only calls the delivered scripts
# (p6_alma.py, p6_groups.py v2, p6_specmap.py); every rule is in their headers.
# ------------------------------------------------------------------------------------------
PY=${PY:-python3}
export MPLBACKEND=Agg OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
set -uo pipefail
cd "$(dirname "$0")"
mkdir -p logs
CPUS=$(getconf _NPROCESSORS_ONLN)
MEM=$(awk '/MemTotal/ {printf "%d", $2/1e6}' /proc/meminfo)

stop() { echo; echo "STOPPED: $1"; echo "Send run_p6_aws.out (and the log named above) to Claude."; exit 1; }
nproc_for() {                       # processes for a stage: min(cores/2, (memory - 4) / GB per case)
  local need=$1 n c
  n=$(( (MEM - 4) / need )); c=$(( CPUS / 2 ))
  [ "$c" -lt "$n" ] && n=$c
  [ "$n" -lt 1 ] && n=1
  echo "${P6_NPROC:-$n}"
}
run_parts() {                       # run_parts <n> <log prefix> <command...> : n parallel --part i/n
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
"$PY" -c "import sys, numpy, scipy, gmsh; print('python', sys.version.split()[0], '| numpy', numpy.__version__, '| scipy', scipy.__version__, '| gmsh', gmsh.__version__)" \
    || stop "python with numpy, scipy and gmsh not found (set PY=...; see the README)"

echo; echo "===== 0. inputs ====="
md5sum p6_groups.py p6_fastsolve.py p6_specmap.py p6_alma.py p6_tempmap.py reference/kernel_adjoint_G5cG6c.csv 2>&1
"$PY" - <<'EOF' || stop "inputs incomplete (see the lines above)"
import hashlib, sys
from pathlib import Path
import numpy as np
need = ['p6_groups.py', 'p6_fastsolve.py', 'p6_specmap.py', 'p6_alma.py', 'p6_tempmap.py',
        'reference/kernel_adjoint_G5cG6c.csv', 'archive/G3/left_direct_mesh.npz']
need += [f'work/materials/Si_Tm{t}_tm.zip' for t in range(150, 701, 50)]
need += [f'work/tempmap/tm{t}_tm_{lev}.json' for t in range(150, 701, 50) for lev in ('G5c', 'G6c')]
need += [f'work/meshes/design/{lev}/x0.35_r0.18_mesh.npz' for lev in ('G5c', 'G6c', 'G7c')]
bad = [p for p in need if not Path(p).exists()]
for b in bad:
    print('   missing:', b)
ok = not bad
if ok:
    with np.load('work/meshes/design/G7c/x0.35_r0.18_mesh.npz', allow_pickle=False) as f:
        h = hashlib.sha256(f['nodes'].tobytes() + f['triangles'].tobytes()).hexdigest()
    stage0 = h == 'adeee36c432a2e13863e13e78f8afc0da6a318f611e9b0d39fffeb33026bf1e4'
    print(f'   G7c mesh content {h[:16]}... -> {"Stage 0 mesh" if stage0 else "NOT the Stage 0 mesh"}')
    ok = stage0
k = hashlib.md5(Path('reference/kernel_adjoint_G5cG6c.csv').read_bytes()).hexdigest() if ok else ''
if ok and k != 'ee87b7bd0a107d3a8f5d067fb5972ea6':
    print('   the kernel table is not the one of the paper'); ok = False
print('   inputs', 'complete' if ok else 'INCOMPLETE')
sys.exit(0 if ok else 1)
EOF

echo; echo "===== 1. AlmaBTE mode tables ====="
NT=$(ls work/phononinfo/*.phononinfo 2>/dev/null | wc -l)
if [ "$NT" -ge 27 ] && "$PY" p6_alma.py check > logs/aws_alma_check.txt 2>&1 && grep -q "A2  PASS" logs/aws_alma_check.txt; then
  echo "   27 tables present and A2 PASS - skipped"
else
  echo "   building AlmaBTE and the 27 tables (about 1 h; log: logs/aws_alma.txt)"
  "$PY" -u p6_alma.py all --no-apt > logs/aws_alma.txt 2>&1
  grep -E "A1|A2 |PASS|FAIL" logs/aws_alma.txt | tail -12
  grep -q "ALMA CHAIN COMPLETE" logs/aws_alma.txt || stop "the AlmaBTE chain did not complete (logs/aws_alma.txt)"
fi

echo; echo "===== 2. p6_groups: selftest, materials, spectral map ====="
"$PY" -u p6_groups.py selftest > logs/aws_groups_selftest.txt 2>&1
grep -E "PASS|FAIL" logs/aws_groups_selftest.txt
grep -q "SELFTEST ALL PASSED" logs/aws_groups_selftest.txt || stop "p6_groups selftest failed (logs/aws_groups_selftest.txt)"
"$PY" -u p6_groups.py materials > logs/aws_groups_materials.txt 2>&1 || stop "materials failed (logs/aws_groups_materials.txt)"
"$PY" -u p6_specmap.py materials > logs/aws_specmap_materials.txt 2>&1 || stop "log8/log16 materials failed (logs/aws_specmap_materials.txt)"
echo "   materials: $(ls work/materials_groups/*.zip | wc -l) files"
"$PY" -u p6_groups.py spectral > logs/aws_groups_spectral.txt 2>&1
grep -E "S0|T_m = 150|T_m = 300|T_m = 700" logs/aws_groups_spectral.txt

echo; echo "===== 3. p6_groups: 108 runs and summary ====="
N=$(nproc_for 12); echo "   $N processes"
run_parts "$N" aws_groups_run p6_groups.py run
"$PY" p6_groups.py summary > logs/aws_groups_summary.txt 2>&1
tail -32 logs/aws_groups_summary.txt
rm -f ../p6_groups_results.zip
zip -q -r ../p6_groups_results.zip work/groups logs/aws_* run_p6_aws.out 2>/dev/null
echo "   safety copy: ../p6_groups_results.zip"
SCHEME=$("$PY" -c "import json; print(json.load(open('work/groups/groups_summary.json'))['converged_scheme'])")
[ "$SCHEME" = "log8" ] || [ "$SCHEME" = "log16" ] || stop "rule NB was not evaluated (some p6_groups runs are missing): run this script again"
echo "   rule NB: converged grouping = $SCHEME"

echo; echo "===== 4. p6_specmap: converged map ====="
"$PY" -u p6_specmap.py check > logs/aws_specmap_check.txt 2>&1
grep -E "PASS|FAIL|Resolved" logs/aws_specmap_check.txt
grep -q "CHECK ALL PASSED" logs/aws_specmap_check.txt || stop "p6_specmap check failed (logs/aws_specmap_check.txt)"
if [ "$SCHEME" = "log8" ]; then NM=$(nproc_for 7); NP=$(nproc_for 13); else NM=$(nproc_for 12); NP=$(nproc_for 24); fi
echo "   map: $NM processes"
run_parts "$NM" aws_specmap_map p6_specmap.py run --stage map
echo "   peak (G7c): $NP processes"
run_parts "$NP" aws_specmap_peak p6_specmap.py run --stage peak
sed -n '2,13p' logs/aws_specmap_peak_1.txt
echo "   bias"
"$PY" -u p6_specmap.py run --stage bias > logs/aws_specmap_bias.txt 2>&1 || stop "bias stage failed (logs/aws_specmap_bias.txt)"
"$PY" p6_specmap.py summary > logs/aws_specmap_summary.txt 2>&1
cat logs/aws_specmap_summary.txt
rm -f ../p6_specmap_results.zip
zip -q -r ../p6_specmap_results.zip work/specmap logs/aws_specmap_* 2>/dev/null

echo; echo "===== 5. results ====="
rm -f ../p6_aws_results.zip
zip -q -r ../p6_aws_results.zip work/groups work/specmap work/materials_groups/materials_groups_summary.json \
    logs/aws_* run_p6_aws.out 2>/dev/null
ls -la ../p6_aws_results.zip
echo "P6 AWS RUN COMPLETE  end $(date -u +%FT%TZ)"
if [ "${P6_SHUTDOWN:-0}" = "1" ]; then
  echo "switching the instance off in 2 minutes (stop, not terminate: the disk and the results stay)"
  sudo shutdown -h +2
fi
exit 0
