# Makefile for RB/Navier Stokes code (Linux, gfortran)
#
#   make            MPI solver                  -> rb
#   make inicond    initial conditions (serial) -> inicond
#   make tools      all the serial tools
#   make rb_ser     serial solver               -> rb_ser
#   make clean      remove objects and executables
#
# The solver and the tools use separate object directories
# (../build/mpi and ../build/ser): there is no NOMPI switch to edit
# and no "make clean" is needed between them. See rules.mk.

MPIF77COMP = mpif77
OMPI_F77   = gfortran

# Gfortran
F77COMP    = gfortran
LINKER     = gfortran
CFLAGS     = -O3 -ffixed-line-length-none -mcmodel=small -std=legacy
LDFLAGS    = -lfftw3 -lm

# NetCDF-Fortran (netcdf4, compression support)
# Adjust these paths if your installation differs
NCFLAGS    = -I/usr/include
NCLDFLAGS  = -lnetcdff -lnetcdf

# Intel Fortran Compiler
#F77COMP   = ifort
#LINKER    = ifort
#CFLAGS    = -O3 -no-prec-div -mcmodel=medium -shared-intel
#LDFLAGS   = -lfftw3 -L ${FFTW_LIBDIR}

include rules.mk
