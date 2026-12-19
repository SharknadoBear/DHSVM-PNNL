#!/bin/bash
#SBATCH --constraint=cpu
#SBATCH --qos=debug
#SBATCH --nodes=1
#SBATCH --time=00:07:00
#SBATCH --job-name=dhsvm-ga-test
#SBATCH --output=smoke-%j.log
set -eo pipefail
module swap gpu cpu
module unload darshan
module swap cray-mpich cray-mpich/8.1.33
export LD_LIBRARY_PATH="$CRAY_MPICH_DIR/lib:$LD_LIBRARY_PATH"
export FI_CXI_OPTIMIZED_MRS=0 FI_CXI_PROV_KEY_CACHE=0 FI_CXI_MR_MATCH_EVENTS=1
ulimit -s unlimited
export OMP_NUM_THREADS=1
export MPICH_ENV_DISPLAY=0
root="$PWD"
bin=$(realpath "$1")
sha256sum "$bin" chiwawa-fixed.tgz
for ranks in 1 4; do
  dir="$root/smoke-$SLURM_JOB_ID/r$ranks"
  mkdir -p "$dir/TestCase/Chiwawa/output" "$dir/run/job"
  tar -C "$dir" -xzf "$root/chiwawa-fixed.tgz"
  cd "$dir/run/job"
  echo "Testing $ranks ranks"
  srun -N1 -n "$ranks" -c 2 --cpu-bind=cores --kill-on-bad-exit=1 "$bin" ../../TestCase/Chiwawa/INPUT.Chiwawa.Baseline >run.log 2>&1 || { tail -50 run.log; exit 1; }
  tail -30 run.log
  wc -l ../../TestCase/Chiwawa/output/*
done
