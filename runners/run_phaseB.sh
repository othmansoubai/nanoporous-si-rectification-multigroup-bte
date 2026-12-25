#!/bin/bash
# ------------------------------------------------------------------------------------------
# run_phaseB.sh -- Paper 6, Stage 2b part 2, phase B (level G7c) on any Linux machine
#                  (AWS, Colab, a workstation). Same work as slurm_p6_tempmap_B.sh on MARWAN,
#                  without Slurm or modules.
#
# Run it INSIDE the p6_tempmap folder that you zipped on MARWAN (it already holds the scripts,
# the materials, the phase A results and the Stage 0 meshes, G7c included):
#     PY=/path/to/python bash run_phaseB.sh          (PY defaults to python3)
#
# Steps (each one stops the run if it fails; nothing is changed before step 4):
#   1. inputs : p6_tempmap.py is the version of 12 Nov (2eed770e...); the 12 materials and the
#               24 phase A result files are present; the G7c mesh is the Stage 0 mesh (adeee36c...)
#   2. meshes : the three meshes are read from the folder (no Gmsh) and have the Stage 0 sizes
#   3. check  : the archived Stage 0 G3 mesh at 300 K, 100 nm gives R = +0.110267053 % (your
#               Stage 2a / self-test value) -> this machine computes the same numbers
#   4. phase B: G7c for the twelve mean temperatures, n processes of 2 threads each,
#               n chosen from the memory (one G7c solve needs about 11-12 GB) and the cores
#   5. summary: three-level tables (G5c, G6c from phase A; G7c from here) and the results zip
#               ../p6_tempmap_results_phaseB.zip
#
# Resumable: run it again after an interruption; finished cases are skipped.
# Prepared for O. Soubai, 18 Nov 2026.
# ------------------------------------------------------------------------------------------
PY=${PY:-python3}
LEVEL=${P6_LEVEL:-G7c}                 # G7c in production (another level only for testing)
GB_PER_PROC=${P6_GB_PER_PROC:-12}
export MPLBACKEND=Agg OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
set -uo pipefail
cd "$(dirname "$0")"
mkdir -p logs
stop() { echo; echo "STOPPED: $1"; echo "Check the preceding log messages before restarting."; exit 1; }

echo "host $(hostname)  start $(date -u +%FT%TZ)  cpus $(nproc)  level $LEVEL"
"$PY" -c "import sys, numpy, scipy; print('python', sys.version.split()[0], '| numpy', numpy.__version__, '| scipy', scipy.__version__)" \
    || stop "python with numpy and scipy not found (set PY=...)"

echo; echo "===== 1. inputs ====="
SHA=$(sha256sum p6_tempmap.py | cut -d' ' -f1)
echo "p6_tempmap.py $SHA"
[ "$SHA" = "2eed770e82d0f64e33a0551ca30a3dd9d9bf1cce5d52f739491b0bab30db30f0" ] \
    || stop "p6_tempmap.py is not the version of 12 Nov 2026"
"$PY" - <<'EOF' || stop "inputs incomplete (see the lines above)"
import hashlib, sys
from pathlib import Path
import numpy as np
TM = range(150, 701, 50)
bad = [f'work/materials/Si_Tm{t}_tm.zip' for t in TM if not Path(f'work/materials/Si_Tm{t}_tm.zip').exists()]
bad += [f'work/tempmap/tm{t}_tm_{lev}.json' for t in TM for lev in ('G5c', 'G6c')
        if not Path(f'work/tempmap/tm{t}_tm_{lev}.json').exists()]
for b in bad:
    print('   missing:', b)
mesh = Path('work/meshes/design/G7c/x0.35_r0.18_mesh.npz')
if not mesh.exists():
    print('   missing:', mesh); sys.exit(1)
with np.load(mesh, allow_pickle=False) as f:
    h = hashlib.sha256(f['nodes'].tobytes() + f['triangles'].tobytes()).hexdigest()
stage0 = h == 'adeee36c432a2e13863e13e78f8afc0da6a318f611e9b0d39fffeb33026bf1e4'
print(f'   12 materials, 24 phase A files: {"present" if not bad else "INCOMPLETE"}')
print(f'   G7c mesh content {h[:16]}... -> {"Stage 0 mesh" if stage0 else "NOT the Stage 0 mesh"}')
sys.exit(0 if (not bad and stage0) else 1)
EOF

echo; echo "===== 2. meshes ====="
"$PY" p6_tempmap.py meshes | tee logs/meshes_B.txt
grep -q "MESHES READY" logs/meshes_B.txt || stop "the meshes differ from Stage 0"

echo; echo "===== 3. machine check (archived Stage 0 G3 mesh, 300 K, 100 nm) ====="
"$PY" - <<'EOF' || stop "the check value is not +0.110267053 %"
import sys
import p6_adjoint as pa
import p6_tempmap as t
nodes, tri = pa.load_mesh('G3', 'left_direct')
r = t.solve_case(nodes, tri, 100.0, t.material_path(300, 'tm'), channels=False)
good = abs(r['R'] - 0.110267053) < 2e-9 and r['converged']
print(f"   R = {r['R']:+.9f} %   (expected +0.110267053 %)  ->  {'PASS' if good else 'FAIL'}")
sys.exit(0 if good else 1)
EOF
echo "machine check PASS"

echo; echo "===== 4. phase B: $LEVEL ====="
MEM=$(awk '/MemTotal/ {printf "%d", $2/1e6}' /proc/meminfo)
N=$(( (MEM - 4) / GB_PER_PROC )); C=$(( $(nproc) / 2 ))
[ "$C" -lt "$N" ] && N=$C
[ "$N" -gt 4 ] && N=4
[ "$N" -lt 1 ] && stop "not enough memory: $MEM GB (one G7c solve needs about $GB_PER_PROC GB)"
N=${P6_NPROC:-$N}
echo "memory $MEM GB, $(nproc) cpus -> $N processes of 2 threads"
TM=(150 200 250 300 350 400 450 500 550 600 650 700)
PIDS=()
for (( i = 0; i < N; i++ )); do
  SET=()
  for (( j = i; j < 12; j += N )); do SET+=("${TM[$j]}"); done
  echo "B$((i+1)): T_m = ${SET[*]} K   (log: logs/run_B$((i+1)).txt)"
  "$PY" -u p6_tempmap.py run --levels "$LEVEL" --Tm "${SET[@]}" >> "logs/run_B$((i+1)).txt" 2>&1 &
  PIDS+=($!)
done
wait "${PIDS[@]}"
for (( i = 1; i <= N; i++ )); do
  echo "B$i: $(grep -c ' R [+-]' logs/run_B$i.txt) cases solved, $(grep -c 'NOT CONVERGED' logs/run_B$i.txt) not converged, $(grep -c 'Traceback' logs/run_B$i.txt) errors"
done

echo; echo "===== 5. summary ====="
"$PY" p6_tempmap.py summary | tee logs/summary_B.txt
rm -f ../p6_tempmap_results_phaseB.zip
zip -q -r ../p6_tempmap_results_phaseB.zip work/tempmap work/materials logs log_*.txt 2>/dev/null
ls -la ../p6_tempmap_results_phaseB.zip
echo "PHASE B COMPLETE  end $(date -u +%FT%TZ)"
exit 0
