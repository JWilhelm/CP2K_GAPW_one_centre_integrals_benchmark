#!/bin/bash
#SBATCH -N 1
#SBATCH --ntasks-per-node=128
#SBATCH --cpus-per-task=1
#SBATCH --exclusive
#SBATCH --mem=0
# Farming with two or more CP2K builds in one node: each line of $LIST is "<build> <run folder>", the run uses
# $M/runtime_<build>/cp2k.psmp with the data directory of its source tree ($M/source<BUILD>/data, e.g. g0 ->
# sourceG0). NPAR lines run at the same time on NMPI cores each; folders with run.out are skipped (resubmittable);
# RUNLIMIT stops a single run (file "timeout"), another non-zero exit code writes the file "crashed".
#   LIST=list.txt NPAR=32 NMPI=4 sbatch --export=ALL -p normal -A <project> -t 1:00:00 -J <name> farm_builds.sbatch
module load DefaultModules toolchain/foss/2025b >/dev/null 2>&1
export M=/scratch/hpc-prf-metdyn/eprop2d1_Jan/54_Claude/cp2k_scf_closed_shell/0000_build_stab_master
export NMPI=${NMPI:?set NMPI} OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_STACKSIZE=256M
top=$PWD
xargs -P ${NPAR:?set NPAR} -L 1 bash -c 'b=$1; d=$2
  cd '"$top"'/$d || exit 0
  [ -e run.out ] && exit 0
  rt=$M/runtime_$b
  CP2K_DATA_DIR=$M/source${b^^}/data LD_LIBRARY_PATH=$rt:$LD_LIBRARY_PATH timeout ${RUNLIMIT:-1d} \
     srun --exact --mem-per-cpu=1875M -n $NMPI -c 1 --cpu-bind=cores $rt/cp2k.psmp -i run.inp -o run.out
  rc=$?
  if [ $rc -eq 124 ]; then touch timeout; elif [ $rc -ne 0 ]; then echo $rc > crashed; fi
  echo "$(date +%T) done $b $d (exit $rc)"' _ < ${LIST:?set LIST}
