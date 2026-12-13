#!/bin/bash
set -e

echo "Starting CI/CD Integrated Test for rbsolve"

cd src/

# Number of MPI processes used by the test
NP=4

# 1. Modify param.h for low resolution: Nx=32, Ny=17 (vertical), Nz=1
# Ny=17 does not divide evenly by NP, so the slices have different
# thickness (5,4,4,4) and the computed Nylmem is rounded up.
# Usually kx is about 2/3 of Nx to dealias. Let's set kx=21, kz=0
echo "Configuring low-resolution grid in param.h"
sed -i.bak 's/parameter *(Nx=.*)/parameter (Nx=32,Ny=17,Nz=1)/g' param.h
sed -i.bak 's/parameter *(kx=.*)/parameter (kx=21,kz=0)/g' param.h
# Set NPROC in the MPI branch only (the NOMPI branch keeps NPROC=1),
# whatever the default value is
sed -i.bak "/^#else/,/^#endif/ s/parameter  *(NPROC=[0-9]*)/parameter  (NPROC=$NP)/" param.h
grep -q "parameter  (NPROC=$NP)" param.h || { echo "Could not set NPROC in param.h"; exit 1; }


# 2. Modify param_namelist for Ra=10.4 and short runtime
echo "Configuring param_namelist for Ra=10.4"
sed -i.bak 's/Ra=.*!/Ra=10.4d0                  !/g' param_namelist
sed -i.bak 's/ttot=.*/ttot=100/g' param_namelist
sed -i.bak 's/nsave=.*/nsave=50/g' param_namelist

# 3. Clean and Compile
echo "Compiling inicond and rb"
make clean
make inicond
make

# 4. Cleanup old files and Run
echo "Executing inicond"
rm -f rb_*.nc nrec.d coord
./inicond

echo "Executing main rb simulation"
mpirun --oversubscribe -np $NP ./rb

echo "CI/CD Test Completed Successfully!"
