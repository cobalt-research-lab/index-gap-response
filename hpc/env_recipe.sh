#!/bin/bash
# GPAW 26.11.0 + libxc 7.0.0 environment for HPC (MPI build). Edit MODULES for your cluster. Run once, interactively.
set -euo pipefail
PREFIX=${PREFIX:-$HOME/gpaw-a36}
MODULES=${MODULES:-"gcc openmpi openblas fftw scalapack python/3.13"}   # site-specific names
module load $MODULES || true
mkdir -p $PREFIX/src && cd $PREFIX/src
curl -LO https://gitlab.com/libxc/libxc/-/archive/7.0.0/libxc-7.0.0.tar.bz2 && tar xjf libxc-7.0.0.tar.bz2
cmake -S libxc-7.0.0 -B libxc-build -DCMAKE_INSTALL_PREFIX=$PREFIX/libxc -DBUILD_SHARED_LIBS=ON -DENABLE_FORTRAN=OFF
cmake --build libxc-build -j 8 && cmake --install libxc-build
python3 -m venv $PREFIX/venv && source $PREFIX/venv/bin/activate
pip install numpy scipy ase==3.30.0 spglib pandas matplotlib gpaw-data==1.2.1
cat > siteconfig.py <<EOS
mpi = True
scalapack = True
fftw = True
libraries = ['xc', 'fftw3', 'scalapack', 'openblas']
library_dirs += ['$PREFIX/libxc/lib']
include_dirs += ['$PREFIX/libxc/include']
runtime_library_dirs += ['$PREFIX/libxc/lib']
EOS
GPAW_CONFIG=$PWD/siteconfig.py pip install --no-binary gpaw gpaw==26.11.0
gpaw info && gpaw -P 4 test 2>/dev/null | tail -3 || true
echo "export A36_ENV=$PREFIX/venv; export LD_LIBRARY_PATH=$PREFIX/libxc/lib:\$LD_LIBRARY_PATH" > $PREFIX/activate_a36.sh
