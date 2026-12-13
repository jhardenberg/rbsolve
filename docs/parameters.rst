Runtime Parameters
==================

The physics and numerics of a given `rbsolve` simulation are controlled entirely at runtime by the text file `param_namelist`. This allows the exact same binary executable to run entirely different regimes without recompiling.

The `param_namelist` File
-------------------------

The file is divided into two logical sections: `&NUMERIC` for integration parameters and `&PHYS` for the physical properties of the fluid and the domain geometry.

&NUMERIC Options
^^^^^^^^^^^^^^^^

.. code-block:: fortran

    &NUMERIC
          ptan=1.7    ! Geometric grid stretching factor (boundary layer)
          qtan=1.5    ! Internal grid mapping
          dt=1e-7     ! Timestep 
          cflmax=0.d0 ! Adaptive timestep: target CFL number (0: fixed dt)
          dtmax=0.d0  ! Adaptive timestep: upper limit for dt (0: none)
          tsave=0.d0  ! Adaptive timestep: time between saves (0: nsave*dt, <0: every nsave steps)
          ttot=4000   ! Absolute final timestep step to reach
          nsave=250   ! How often to save snapshot fields (in steps)
          nsnc=1000   ! Switch to a new NetCDF output file every nsnc steps
          alfa=0.0d0, ...  ! Timestepping coefficients 
    &END

* ``ttot`` sets the final absolute step number where the run will stop.
* ``nsave`` is the cadence. Snapshot records will be generated every ``nsave`` steps.
* ``nsnc`` controls file chunking. For example, if ``nsnc=1000``, the code groups saves such that records generated in the interval `[0, 1000)` go to ``rb_0000000.nc``, steps `[1000, 2000)` go to ``rb_0001000.nc``, etc.

Adaptive timestep
^^^^^^^^^^^^^^^^^

With ``cflmax=0`` (the default) the timestep is fixed at ``dt`` and the run stops if the vertical CFL number exceeds 0.5.

With ``cflmax>0`` the timestep is adapted. Every ``NCHECKCFL`` steps (10, set in ``config.h``) it is set so that

.. math::

    \Delta t \left[ \max \left( k_{x,max}|u| + \frac{|v|}{\Delta y} + k_{z,max}|w| \right) + |\Omega| \right] = \mathrm{cflmax}

where the maximum is over the grid, :math:`k_{x,max}` and :math:`k_{z,max}` are the largest retained horizontal wavenumbers, :math:`\Delta y` is the local vertical spacing and :math:`\Omega` the rotation rate. The time stepping scheme is stable for advection up to about 1.7.

* The timestep never exceeds the stability limit of the explicit diffusion, computed from the grid, nor ``dtmax`` if this is set.
* It can grow by at most 10% per check and is reduced at once when needed.
* ``dt`` in the namelist is not used as the timestep, which is set by the first check at the start of the run (also on restart). It defines the length of a nominal step, see below.
* The log lines gain two fields: ``DT:`` (the new timestep) and ``CFLT:`` (the total CFL number, as defined above, of the steps just taken). The run stops if this exceeds 1.7.

**Saving at fixed times.** With the adaptive timestep the fields are saved every ``tsave`` time units, counted from the time at which the run starts. The default ``tsave=0`` stands for ``nsave*dt``, the interval of a run with the fixed timestep ``dt``.

* Each save advances the step number by ``nsave``. Between saves the step number is the time since the last save in units of ``tsave/nsave``, so that ``ttot``, ``nsave`` and ``nsnc`` count nominal steps of length ``dt`` (with the default ``tsave``). The step number in the log, in the file names and in ``nrec.d`` is this nominal one.
* The same namelist therefore produces records at the same times, with the same step numbers and in the same files, with ``cflmax=0`` and with ``cflmax>0``. A run can be continued with either.
* The timestep is shortened where needed to end exactly at a save time.
* The run ends with the save of step ``ttot`` (or at step ``ttot``, if this is not a multiple of ``nsave``).
* The log lines are still written every ``NCHECKCFL`` real steps, so their step numbers are not equally spaced.
* With ``tsave<0`` the fields are saved every ``nsave`` real steps instead. ``ttot``, ``nsave`` and ``nsnc`` are then numbers of real steps and the records are not equally spaced in time; the time of each record is stored in the output.

&PHYS Options
^^^^^^^^^^^^^

.. code-block:: fortran

    &PHYS
          DD=1.d0                 ! Vertical domain extension
          Lx=6.28318530717958     ! Domain length in X
          Lz=6.28318530717958     ! Domain length in Z
          Re=300.d0               ! Reynolds number (Prandtl, NS)
          Ra=1e7                  ! Rayleigh number (RB)
          Pr=0.71d0               ! Prandtl number
    &END

1. **Domain Size**: The aspect ratio is strictly given by :math:`Lx / DD` and :math:`Lz / DD`. In the example above, an aspect ratio of :math:`2\pi \times 2\pi` is used.
2. **Rayleigh Number (Ra)**: Controls the strength of buoyancy forces versus viscous forces. Higher Ra creates more intense turbulence and a thinner thermal boundary layer.
3. **Prandtl Number (Pr)**: Ratio of momentum diffusivity to thermal diffusivity. A value of `0.71` corresponds approximately to air.

Grid Resolution Modification
----------------------------

The spatial resolution (the number of grid points or Fourier modes) is strictly defined in `src/param.h`. Changing these requires a full re-compilation.

* ``Nx``, ``Nz``: Number of points in the X and Z physical directions.
* ``Ny``: Number of vertical grid levels.
* ``nwax``, ``nwaz``: The spectral cutoff modes in X and Z.
