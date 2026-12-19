#!/bin/bash
#SBATCH --constraint=cpu
#SBATCH --qos=debug
#SBATCH --nodes=1
#SBATCH --time=00:12:00
#SBATCH --job-name=dhsvm-ga-build
#SBATCH --output=build-%j.log
set -eo pipefail
module swap gpu cpu
module unload darshan
module swap cray-mpich cray-mpich/8.1.33
export LD_LIBRARY_PATH="$CRAY_MPICH_DIR/lib:$LD_LIBRARY_PATH"
export FI_CXI_OPTIMIZED_MRS=0 FI_CXI_PROV_KEY_CACHE=0 FI_CXI_MR_MATCH_EVENTS=1
ulimit -s unlimited
module -t list
export OMP_NUM_THREADS=1
export CC=cc CXX=CC
root="$PWD"
work="$root/build-$SLURM_JOB_ID"
mkdir -p "$work"
cd "$work"
tar xzf "$root/ga-be84c79.tgz"
tar xzf "$root/pnnl-29da294.tgz"
cmake -S ga -B ga-build -DCMAKE_BUILD_TYPE=Release -DCMAKE_C_FLAGS=-Wno-error=incompatible-pointer-types -DCMAKE_INSTALL_PREFIX="$work/ga-install" \
   -DENABLE_FORTRAN=OFF -DENABLE_CXX=OFF -DENABLE_TESTS=OFF -DENABLE_BLAS=OFF \
   -DGA_RUNTIME=MPI_RMA -DCMAKE_INSTALL_LIBDIR=lib
cmake --build ga-build -j 12
cmake --install ga-build
lib=$(find "$work/ga-install" -name libga.a -print -quit)
test -s "$lib"
ga="$work/ga-install"
cmake -S ref -B model -DCMAKE_BUILD_TYPE=Release -DCMAKE_C_FLAGS="-fcommon -Wno-error=implicit-function-declaration -Wno-error=incompatible-pointer-types -Wno-error=int-conversion" \
  -DGA_INCLUDE_DIR="$ga/include/ga" -DGA_LIBRARY="$lib" -DARMCI_LIBRARY="$ga/lib/libarmci.a" -DGA_EXTRA_LIBS="$ga/lib/libcomex.a;m;pthread" \
  -DCHECK_COMPILATION_ONLY=ON -DDHSVM_USE_NETCDF=OFF -DDHSVM_USE_X11=OFF -DDHSVM_USE_RBM=OFF
cmake --build model --target DHSVM -j 12
sha256sum model/DHSVM/sourcecode/DHSVM
