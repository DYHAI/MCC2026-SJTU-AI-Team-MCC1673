#!/bin/bash
# 最终提交运行：MCC2026 决赛 12-MCC20261673
# 代码 = ROMS_opt_v469（当前最佳 full 34:28.79，vali 全 RMSE=0）
# 固定节点 i17r1n[08-11]：v469 最佳实测节点组，当前整组空闲
#SBATCH -p kshcexclu06
#SBATCH -N 4
#SBATCH -n 64
#SBATCH --exclusive
#SBATCH --nodelist=i17r1n[08-11]
#SBATCH --time=04:00:00
#SBATCH -J final_v469
#SBATCH -o /public/share/mcc2026_final/final/12-MCC20261673/slurm_final_%j.out
#SBATCH --chdir=/public/share/mcc2026_final/final/12-MCC20261673
set -euo pipefail

ROOT=/public/share/mcc2026_final/final/12-MCC20261673
cd "$ROOT"

# v469 补丁完整性守卫（与 v469 full_v469.sh 相同）
grep -q V469_KNIFE ROMS/Nonlinear/gls_corstep.F || { echo PATCH_MISSING; exit 9; }
! grep -q 'streaming-stores' Compilers/Linux-ifort.mk || { echo STREAMING_LEAK; exit 9; }

module purge
module load mathlib/netcdf/4.4.1/intel mpi/hpcx/2.7.4/intel-2017.5.239 mathlib/hdf5/1.8.20/intel compiler/intel/2017.5.239
export PATH=/opt/hpc/software/mpi/hpcx/v2.7.4/intel-2017.5.239/bin:$PATH
export LANG=C LC_ALL=C
export TMPDIR="$ROOT/.tmp" TEMP="$TMPDIR" TMP="$TMPDIR"
mkdir -p "$TMPDIR" output

[[ -x oceanM ]] || { echo MISSING_OCEANM; exit 9; }
export OMP_NUM_THREADS=1
ulimit -s unlimited; ulimit -l unlimited

TAG=final_v469
IN=ROMS/External/ocean_SCS_Dongsha60_bio15.in
TC="time_cmd_${TAG}_${SLURM_JOB_ID}.txt"
LG="log_opt_${TAG}_${SLURM_JOB_ID}.txt"
rm -f "$TC" "$LG" output/*.nc 2>/dev/null || true

echo "FULL_START=$(date -Iseconds) HOST=$(hostname)"
md5sum oceanM
stdbuf -oL -eL /usr/bin/time -f "TIME_REAL_SEC=%e\nTIME_USER_SEC=%U\nTIME_SYS_SEC=%S\nTIME_REAL=%E" \
  -o "$TC" mpirun -np 64 ./oceanM "$IN" > "$LG" 2>&1

cp -f "$TC" "time_cmd_${TAG}.txt"
cp -f "$LG" "log_opt_${TAG}.txt"
echo "FULL_END=$(date -Iseconds)"
cat "$TC"
grep 'ROMS/TOMS: DONE' "$LG" | tail -1 || true
