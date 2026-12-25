#!/bin/bash
# --------------------------------------------------------------------------------------
# Paper 6 - rectification map with the converged phonon spectrum (p6_specmap.py) on MARWAN.
#
# Submit it AFTER the p6_groups job has finished (its summary chooses the grouping), e.g.
#     sbatch --dependency=afterok:<p6_groups job id> slurm_p6_specmap.sh
#
# ONE job, 8 cores, 56 GB. Steps:
#   1. check  : C0-C3 (fast-solver machine check, materials of the 12 T_m, meshes) must print
#               CHECK ALL PASSED, otherwise the job stops by itself
#   2. map    : the resolved (T_m, L) points on G5c and G6c, four processes
#   3. peak   : G7c at the three sizes around each maximum (four processes; two for log16,
#               whose G7c cases need ~22 GB each)
#   4. bias   : bias law at 300 K, 100 nm, G6c (one process)
#   5. summary
# Resumable: submit again if it stops; finished cases are skipped. No existing file is replaced.
# --------------------------------------------------------------------------------------
#SBATCH --job-name=p6_specmap
#SBATCH --partition=shortq
#SBATCH --time=20:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=56G
#SBATCH --output=logs/p6_specmap_%j.out
#SBATCH --error=logs/p6_specmap_%j.err

module purge
module load GCCcore/12.3.0 Python/3.11.3-GCCcore-12.3.0 libGLU/9.0.3-GCCcore-12.3.0
source ~/paper6/p6_env/bin/activate
set -uo pipefail
export MPLBACKEND=Agg OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
cd "${SLURM_SUBMIT_DIR:-$PWD}"
mkdir -p logs
echo "host $(hostname)  start $(date -u +%FT%TZ)"
md5sum p6_specmap.py p6_groups.py p6_fastsolve.py

echo; echo "===== 1. check (must end with CHECK ALL PASSED) ====="
python -u p6_specmap.py check | tee logs/specmap_check.txt
if ! grep -q "CHECK ALL PASSED" logs/specmap_check.txt; then
  echo "STOPPED: the check failed. See logs/specmap_check.txt for details."; exit 0
fi

echo; echo "===== 2. map: G5c and G6c, four processes ====="
for i in 1 2 3 4; do
  python -u p6_specmap.py run --stage map --part $i/4 > logs/specmap_map_$i.txt 2>&1 &
done
wait
grep -h "NOT CONVERGED\|Error" logs/specmap_map_*.txt || echo "map: no failure reported"

echo; echo "===== 3. peak: G7c around each maximum ====="
SCHEME=$(python -c "import json; print(json.load(open('work/groups/groups_summary.json'))['converged_scheme'])")
NP=4; [ "$SCHEME" = "log16" ] && NP=2
echo "grouping $SCHEME: $NP processes"
for i in $(seq 1 $NP); do
  python -u p6_specmap.py run --stage peak --part $i/$NP > logs/specmap_peak_$i.txt 2>&1 &
done
wait
head -14 logs/specmap_peak_1.txt

echo; echo "===== 4. bias law ====="
python -u p6_specmap.py run --stage bias | tee logs/specmap_bias.txt

echo; echo "===== 5. summary ====="
python p6_specmap.py summary | tee logs/specmap_summary.txt
echo "end $(date -u +%FT%TZ)"
exit 0
