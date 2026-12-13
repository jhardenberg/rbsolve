Compilation & Configuration
===========================

``rbsolve`` leverages conditional compilation to enable or disable major model components and optimizations without branching the code. This is managed via the ``src/config.h`` file.

Basic Build
-----------

To compile the model on macOS or Linux:

.. code-block:: bash

    cd src/
    make inicond
    make

This produces two executables in ``src/``:

1. ``inicond``: Generates the initial condition files (serial).
2. ``rb``: The main simulation binary (MPI).

The solver is compiled with MPI and the tools without it, into two separate object directories at the top of the repository (``build/mpi`` and ``build/ser``). Nothing has to be edited in the Makefile to switch between them and no ``make clean`` is needed. Other targets:

* ``make tools``: all the serial tools (their sources are in ``tools/``), or ``make prof``, ``make nusselt``, ... for a single one.
* ``make rb_ser``: a serial version of the solver.
* ``make clean``: removes objects and executables.

Compiler settings are at the top of ``src/Makefile`` (``src/Makefile.macos`` on macOS, where plain ``make -f Makefile.macos`` builds the serial solver ``rb_ser``). The rules are in ``src/rules.mk``, shared by both.

config.h Options
----------------

The ``config.h`` file contains C-preprocessor macros that fundamentally alter the equations or I/O methods. Once you change these, you **must** recompile the code.

Key definitions:

* ``#define TEMPERATURE``: Includes the active temperature scalar field, necessary for Rayleigh-Bénard convection.
* ``#define SALINITY``: Enables a second active scaler (e.g., for double-diffusive convection).
* ``#define NETCDF_OUTPUT``: Overrides the legacy unformatted binary grid outputs, saving standard ``.nc`` NetCDF4 files in physical space.
* ``#define SAVE_PRESSURE``: Instructs the code to explicitly write the pressure field `p` to disk alongside velocity and temperature. Note that pressure can also be diagnostically recovered from the velocity field.
* ``#define PRINF``: Enables the calculation of the pressure influence matrix (usually for specialized boundary conditions).
* ``#define LINSTABDBG``: Outputs extensive diagnostic information on linear stability to unit `20`.

Example Configuration
---------------------

To run a classical Rayleigh-Bénard setup with standard NetCDF output:

.. code-block:: C

    // Inside config.h
    #define TEMPERATURE
    #undef SALINITY
    #define NETCDF_OUTPUT
    #undef SAVE_PRESSURE
    #undef PRINF

After editing, run ``make`` again: all objects are rebuilt when ``config.h`` or ``param.h`` change.

MPI Compilation
---------------

``make`` (or ``make rb``) always builds the MPI solver, using the wrapper set in ``MPIF77COMP`` in the Makefile.

1. **Edit the Grid Parameters**:
   The MPI domain decomposition is hardcoded at compile time. Open ``src/param.h`` and locate the ``#ifndef NOMPI`` block at the bottom.
   Change the ``NPROC`` parameter to exactly match the number of cores you intend to run on (e.g., ``NPROC=2``). The slice thickness ``Nylmem`` is computed from it (``Ny/NPROC`` rounded up); with ``AUTO_WEIGHTS`` or ``AUTO_BALANCE`` add spare levels with ``NYLMEM_EXTRA`` in ``config.h``.

2. **Compile & Run**:

   .. code-block:: bash

       make inicond
       make

   You can then launch the binaries using your system's MPI launcher:

   .. code-block:: bash

       ./inicond
       mpirun -np 2 ./rb
