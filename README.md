[![DOI](https://zenodo.org/badge/92587374.svg)](https://zenodo.org/badge/latestdoi/92587374)
![stand with Ukraine](https://badgen.net/badge/stand%20with/UKRAINE/?color=0057B8&labelColor=FFD700)
[![Documentation Status](https://readthedocs.org/projects/rbsolve/badge/?version=latest)](https://rbsolve.readthedocs.io/en/latest/?badge=latest)

# RBsolve
## Pseudospectral Rayleigh-Bénard Solver

(c) 2020      Non-homogeneous boundaries and Infinite Prandtl convection by J. von Hardenberg (PoliTO)

(c) 2003-2013 Rayleigh-Bénard, Double diffusion by J. von Hardenberg (ISAC-CNR) 

(c) 2003      MPI version by J. von Hardenberg (ISAC-CNR) and G. Passoni (POLIMI)

(c) 2002      Navier-Stokes version by G. Passoni (POLIMI)

## Very short code description ##

RBsolve is a CFD code for Rayleigh-Benard (natural convection) problem simulation with Boussinesq approximation.
The code is written in FORTRAN and solves a system of coupled equations for momentum and temperature in the incompressibility hypothesis.
Introduction of a second active scalar (for solving a double diffusive problem) or of a constant lapse rate or rdiative cooling are additional available options.

## Numerical features ##

Time advancement is performed using a third-order Runge-Kutta method (Kim and Moin, J. Comp. Phys. 59 (2), 1985). 
Spatial integration is based on a pseudospectral method for the horizontal directions and a finite differences method for the vertical dimension, using a grid which is denser close to the vertical boundaries. A horizontal periodic geometry is assumed.
MPI parallelization is available and performed using a vertical partitioning in slices.

The convention in is this code is to call _x_ and _z_ the horizontal coordinates and _y_ the vertical. Correspondingly the velocity components are _(u,w,v)_

## Configuration ##

### config.h ### 
The file `config.h` contains options which define the physical structure of the model.

* `ONLY2D`:  If you want a 2D problem.  This option reduces the 3D domain to a 2D one using x and y directions. Remember to set also `kzmax=1` in `param.h`	
* `TEMPERATURE`: if defined, a convective problem is solved (RB). Else the Navier-Stokes equations are solved.
* `FINGER, SALINITY`: to run a salt fingering experiment. `SALINITY` adds the second scalar, `FINGER` chooses a particular scaling of the equations.
* `FREE_SLIP_BOTTOM`, `FREE_SLIP_TOP`:  Choose _free slip_ velocity  conditions for top or bottom boundaries (no slip is default mode).
* `FLUXT_BOTTOM`, `FLUXT_TOP`: used to define fixed flux thermal boundary conditions.
* `FLUXS_BOTTOM`, `FLUXS_TOP`: used to define fixed flux haline boundary conditions.
* `NOFLUX_BOTTOM`, `NOFLUX_TOP`: alternative to set adiabatic boundaries. Equivalent to `FLUXT_TOP 0.d0` (but spares one line of code).
* `TEMPERATURE_BOTTOM`, `TEMPERATURE_TOP`: Dirichlet thermal BCs for top and bottom.
* `SCALAR_BOTTOM`, `SCALAR_TOP`:  Dirichlet haline BCs for top and bottom.
* `PATTERNT_BOTTOM`, `PATTERNT_TOP`: Non-homogeneous Dirichlet BC. Requires files `temperature_bottom.dat` and/or `temperature_top.dat`. 
* `PRESSURE_GRADIENT`: defines a mean pressure gradient (useful for NS experiments)
* `NETCDF_OUTPUT`: enables NetCDF4 output (see [Output Formats](#output-formats) below).
* `SAVE_PRESSURE`: also save the pressure field (works in both classic and NetCDF modes; off by default).

At the bottom of config.h notice the following definitions (for the Rayleigh-Benard problem):

    #define VDIFF (Pr)
    #define BUOYT (Ra*Pr)
    #define TDIFF (1.d0)

which imply that the problem is solved using the normalization where in the equations: `Pr` is in front of the Laplacian in the momentum equation, `Ra*Pr` is in front of the buoyancy term and thermal diffusivity is 1. That is, the equations are non-dimensionalized respect to the diffusive time scale. Other scalings (such as `PRANDTL` or `FINGER`) are possible.

A clarification on the use of the options: to set Dirichlet BCs for example at the top boundary, set `TEMPERATURE_TOP` and not `FLUXT_TOP`.
To set flux BCs for example at the top boundary, set `FLUXT_TOP` and not `TEMPERATURE_TOP`.
To set non-homogeneous BCs read from a file you will need to set both `PATTERNT_TOP` and `TEMPERATURE_TOP`. The temperature value specified by `TEMPERATURE_TOP` is ignored.

### param.h ###

The file `param.h` is used to select the resolution of the model. The model uses statically allocated arrays, so resolution has to be chosen at compile time.

* _Spatial resolution_

To set the spatial resolution, uncomment a triplet of Nx, Nz (the horizontal resolution) and Ny (the vertical resolution).
The code follows an engineering convention by which the vertical is y.

* _Spectral resolution_

Also the spectral resolution has to be defined. These should take into account de-aliasing. 
For this code a 4/5 dealiasing (softer than the classical 2/3) has sometimes been found to work well, even if a 2/3 dealiasing is the safe option to avoid aliasing artifacts. 
So, set kx=4/5 Nx and kz=4/5 Nz (rounded to the closest even integer) or kx=2/3 Nx and kz=2/3 Nz.

If you are compiling for MPI you will also need to set the number of processes (at the bottom of the file):

    parameter  (NPROC = ...)

where NPROC is the number of cores you plan to use. It must match the number given to `mpirun -n`.

`Nylmem`, the number of vertical layers allocated for the 'slice' associated with each core, is computed from it: it is `Ny/NPROC` rounded up, the largest slice of the even split used by the code. If you enable `AUTO_WEIGHTS` or `AUTO_BALANCE`, slices can be uneven and need spare layers: set `NYLMEM_EXTRA` in `config.h`.

_Example:_
 
    parameter  (NPROC=8)
   
for the Ny=129 case gives Nylmem=17.


### param_namelist ###

We recently changed the configuration file to a standard Fortran namelist. It is still possible to use the old format (param0) by commenting `#define NAMELIST_PARAMS`in `config.h`.

Set up  the file param_namelist with all the physical parameters for the experiment (this is only a subset of the possible parameters):

    &NUMERIC
      dt=1e-6     ! Timestep (with cflmax>0: the length of one nominal step)
      cflmax=0.d0 ! Adaptive timestep: target CFL number (0: fixed dt)
      dtmax=0.d0  ! Adaptive timestep: upper limit for dt (0: none)
      tsave=0.d0  ! Adaptive timestep: time between saves (0: nsave*dt, <0: every nsave steps)
      ttot=50000  ! Total number of steps
      nsave=250   ! How often to save (in steps)
      nsnc=20000  ! Switch to a new NetCDF file every nsnc steps (NetCDF mode only)
    &END

    &PHYS
      Lx=6.28318530717958   ! Domain length
      Lz=6.28318530717958   ! Domain width
      Ra=1e7                ! Rayleigh number
      Pr=0.71d0             ! Prandtl number
      Omegay=0.d0           ! Rotation component y direction
      Omegaz=0.d0           ! rotation component z direction
      lapse=0.d0            ! Lapse rate
      Re=300.d0             ! Reynolds number
    &END

With `cflmax>0` the timestep is adapted during the run to keep the CFL number at `cflmax` (see the documentation, "Adaptive timestep"). The fields are then saved at fixed times, by default every `nsave*dt` time units, and `ttot`, `nsave` and `nsnc` count nominal steps of length `dt`. The same namelist therefore gives records at the same times, with the same step numbers and in the same files, as a run with the fixed timestep `dt`.

Not all parameters are used for all configurations. For example `lapse`and `Re` are ignored for the standard Rayleigh-Bénard problem.

## Compiling ##

Edit `src/Makefile` to set up your compiler and its options. The build rules themselves are in `src/rules.mk`, shared with `Makefile.macos`.

From the `src` directory:

    make            # MPI solver -> rb
    make inicond    # initial conditions (serial) -> inicond
    make prof       # any other tool (serial)
    make tools      # all the tools
    make rb_ser     # serial solver -> rb_ser

The solver is compiled with MPI and the tools without (`-DNOMPI`), into two separate object directories, `build/mpi` and `build/ser` at the top of the repository. There is no switch to edit in the Makefile and no `make clean` is needed between the two. Objects are rebuilt when `config.h` or `param.h` change. The executables are written in `src`.

The sources of the tools are in the `tools` directory.

On **macOS with Apple Silicon (arm64)** use `Makefile.macos` instead:

    make -f Makefile.macos            # serial solver -> rb_ser
    make -f Makefile.macos rb         # MPI solver -> rb
    make -f Makefile.macos inicond

The `Makefile.macos` uses Homebrew paths (`/opt/homebrew`) for both fftw3 and the NetCDF libraries.

## Output Formats ##

### Classic Fortran unformatted (default) ###

By default, each variable and each timestep is saved as a separate binary file named `X0000NNN.unf` (where `X` is the variable name and `NNN` is the timestep). The file `nrec.d` always records the latest saved timestep for restart.

### NetCDF4 (optional) ###

Enable NetCDF4 output by uncommenting `#define NETCDF_OUTPUT` in `config.h`. This requires the **NetCDF-Fortran** library to be installed.

In this mode all variables are saved together in a single NetCDF4 file per rotation window, with HDF5/deflate compression (level 4). Files are named:

    rb_0000000.nc    steps 0–19999
    rb_0020000.nc    steps 20000–39999  (etc.)

The rotation window size is controlled by `nsnc` in `param_namelist` (default 20000 steps). Within each file, one record is appended every `nsave` steps. This design limits data loss to at most one rotation window if a run is interrupted.

The NetCDF coordinate dimensions are `(kx, kz, yi, time)`: complex fields are stored as separate `_re` and `_im` float variables.

To optionally also save the pressure field in NetCDF (or classic) mode, uncomment `#define SAVE_PRESSURE` in `config.h`.

**Installing NetCDF-Fortran on macOS:**

    brew install netcdf netcdf-fortran

The Makefile paths assume the default Homebrew Cellar locations. Adjust `NC_F_PREFIX` and `NC_C_PREFIX` in the Makefile if your installation differs.

## Running ##

It's highly recommended to create a separate 'run' directory and to copy there the following files:

* `param_namelist` (the main parameter file)
* `rb`  (the executable)
* `inicond` (if creating fresh initial conditions)

You can create initial conditions with `inicond`, which generates a randomly perturbed linear conductive temperature profile. It writes initial fields for u, v, w and t (in classic mode as `.unf` files, in NetCDF mode as `rb_0000000.nc`) and creates `nrec.d` containing timestep 0.

The file `nrec.d` always records the latest saved timestep. When the code starts it checks for this file and restarts from the timestep it indicates. Launch the code with

    mpirun -n 4 ./rb

## Tools ##

The subdirectory 'tools' contains some useful tools.
In order to compile them you will need to copy them to the same source directory as the rest of the code.
The command alone gives a short explanation on its usage. Below a short list with some examples:

_prof_ : extracts vertical temperature profiles and save it in a file (*.prf).

Usage example: `./prof t 2000` 

_sectionh/sectionv_ : extract horizontal and vertical slices.

Usage examples: `./sectionv t 96 2000` (component=t, vertical section at y=96, step=2000).

Usage examples: `./sectionh w 15 400` (component=w, horizontal section at y=15, step=400)

If you specify a negative position for the vertical slice, sectioning is in the y-z plane.

_spectrumh_ : compute horizontal spectrum (for a specified component) and save it in a file (*.spe).

Usage example: `./spectrumh u 50 4000` (component=u, y=50, step=4000)

_nusselt_ : computes the nusselt number  Nu = 1 + <wT> to estimates heat flux.

Usage example: `./nusselt 2000` (Nusselt step=2000)

_cfl_ : computes the CFL number in the selected range. 

Usage: `./cfl 2000 3000 40 `

## Usage examples ##

The example code is set up for a Ra=1e7 run, starting from an initial conductive solution with RB standard Dirichlet BCs. 
The code is set up for a MPI run with 8 cores.

After setting up the Makefile correctly for your compiler (see above) you can try the following:
 
1. Create some tools:

    make inicond   
    make sectionh 
    make sectionv
    make prof

2. Compile, create initial conditions and run the code:

    make
    ./inicond
    mpirun -n 4 ./rb

3. Make a vertical profile (at time 2000):

     `./prof t 2000`

4. Make a vertical section (at y=96, step=2000):

    `./sectionv t 96 2000`


## References ##

[1] J. von Hardenberg; D. Goluskin; A. Provenzale; E. A. Spiegel. Generation of Large-Scale Winds in Horizontally Anisotropic Convection. Physical Review Letters, Volume 115, Issue 13, id.134501 (2015).

[2] J. von Hardenberg, A.Parodi, G. Passoni, A. Provenzale, E.A Spiegel. Large-scale patterns in Rayleigh-Benard convection. Physics Letters A, 372, 2223-2229 (2008).

[3] A. Parodi, J. von Hardenberg, G. Passoni, A. Provenzale and E.A Spiegel. Clustering of plumes in turbulent convection. Phys. Rev. Lett. 92 (19), 194503 (2004).

[4] G. Passoni, G. Alfonsi, and M. Galbiati, Int. J. Numer. Methods Fluids 38, 1069 (2002).

