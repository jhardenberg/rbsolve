# Changelog

Notable changes in the `master` branch are summarized here in a format inspired by [Keep a Changelog](https://keepachangelog.com/). The history starts from the [`v1.1.0`](https://github.com/jhardenberg/rbsolve/releases/tag/v1.1.0) release. Each pull request adds one entry of one or two lines under Unreleased; the comparison links give the full commit history.

## [Unreleased](https://github.com/jhardenberg/rbsolve/compare/v1.2.0...master)

- **Namelist defaults:** `src/param_namelist` now uses the adaptive timestep (`cflmax=1`) with `dt=5e-7`, `ttot=100000` and `nsnc=10000`. The CI test and the benchmark set a fixed timestep themselves, so they are unchanged ([#26](https://github.com/jhardenberg/rbsolve/pull/26)).
- **No silent start from rest:** The solver now stops with a message when `nrec.d` holds no restart record, instead of starting from zero fields; this happened when `inicond` had failed. It also no longer creates an empty `nrec.d` ([#25](https://github.com/jhardenberg/rbsolve/pull/25)).
- **Adaptive timestep:** New namelist parameters `cflmax` and `dtmax`: with `cflmax>0` the timestep follows a target CFL number, limited by the diffusive stability limit and by `dtmax`, and the fields are saved at fixed times, every `nsave*dt` as in a fixed-step run with the same namelist. The default `cflmax=0` keeps the fixed `dt` ([#22](https://github.com/jhardenberg/rbsolve/pull/22)).
- **Time-stepping coefficient `beta(1)` (changes results):** `src/param_namelist` had `beta(1)=1.5333` instead of 0.5333, which applied diffusion, buoyancy and rotation twice per step; runs made with it correspond to half the Rayleigh number, see [#23](https://github.com/jhardenberg/rbsolve/issues/23). The value is corrected and a warning is printed when the coefficients are inconsistent ([#24](https://github.com/jhardenberg/rbsolve/pull/24)).
- **Pressure solver scaling:** In the parallel tridiagonal solver each process now solves the reduced system only for its own block of horizontal modes, where before every process gathered and solved all of it. Results are unchanged; on the benchmark case 43 processes are 2.4 times faster ([#21](https://github.com/jhardenberg/rbsolve/pull/21)).
- **Speed benchmark:** New `tests/benchmark.sh` (also a Slurm job script) builds a fixed 192x129x192 rotating case in a scratch directory and reports the wall time per step and the final energies, as a baseline for performance work ([#20](https://github.com/jhardenberg/rbsolve/pull/20)).
- **Compiler warnings:** The solver and all the tools build without gfortran warnings (the legacy FFT in `fourier1_tmpt.F` is compiled only without `HAVE_FFTW`): reordered the `ALLPARA` common block, fixed a loop bound in the unused no-restart branch of `main.F`, and separated the real and complex `MPI_ALLGATHER` calls. The tools `coherence`, `kmax`, `spectrumh`, `vort` and `vort3d` now use `allpara.h`; their private copy of the common block was out of date, so they read wrong parameters ([#19](https://github.com/jhardenberg/rbsolve/pull/19)).
- **Automatic `Nylmem`:** `Nylmem` is computed in `param.h` as `Ny/NPROC` rounded up, so only `NPROC` is set by hand; `NYLMEM_EXTRA` in `config.h` adds spare levels for `AUTO_WEIGHTS`/`AUTO_BALANCE`. The CI test runs on 4 processes with `Ny=17`, an uneven split ([#17](https://github.com/jhardenberg/rbsolve/pull/17)).
- **Separate build directories:** The MPI solver and the serial tools are built side by side in `build/mpi` and `build/ser`, so `NOMPI` is no longer edited in the Makefile: `make` builds `rb`, `make rb_ser` the serial solver, `make inicond` or `make tools` the tools. Tool sources are taken from `tools/`; targets without sources were removed ([#16](https://github.com/jhardenberg/rbsolve/pull/16)).

## [v1.2.0](https://github.com/jhardenberg/rbsolve/compare/v1.1.0...v1.2.0) — 2026-12-13

Changes from the `v1.1.0` tag to the `v1.2.0` tag.

### Main changes

- NetCDF4 output and restart, as an alternative to the classic one-file-per-field format ([#8](https://github.com/jhardenberg/rbsolve/pull/8)).
- Rotation that varies in the horizontal, read from a pattern file ([#12](https://github.com/jhardenberg/rbsolve/pull/12), corrected in [#13](https://github.com/jhardenberg/rbsolve/pull/13)).
- Sphinx documentation and a CI test that builds and runs the code.

### Detailed changes

- **NetCDF restart under MPI:** Fixed an out-of-bounds read of the NetCDF initial fields that crashed or silently corrupted MPI runs at startup; removed leftover debug printing of integer columns ([#15](https://github.com/jhardenberg/rbsolve/pull/15)).
- **Reality condition:** The `kx=0` modes are made Hermitian in `inicond` and once at solver startup, so saved spectral fields correspond to real physical fields ([#14](https://github.com/jhardenberg/rbsolve/pull/14)).
- **Patterned rotation fix:** The pattern × velocity Coriolis terms are computed in physical space; before, they were multiplied mode by mode, which is not the product. Results obtained with `ROTATION_PATTERN_Y/Z` before this fix are wrong ([#13](https://github.com/jhardenberg/rbsolve/pull/13)).
- **Rotation pattern:** New options `ROTATION_PATTERN_Y` and `ROTATION_PATTERN_Z` multiply `Omegay`/`Omegaz` by a horizontal pattern read from `rotation_pattern_{y,z}.dat` ([#12](https://github.com/jhardenberg/rbsolve/pull/12)).
- **Default Makefile paths:** The default `Makefile` uses standard Unix library paths; `Makefile.macos` keeps the Homebrew ones ([#11](https://github.com/jhardenberg/rbsolve/pull/11)).
- **CI:** GitHub Actions workflow that compiles the code and runs a low-resolution test on 2 MPI processes ([#10](https://github.com/jhardenberg/rbsolve/pull/10)).
- **Documentation:** Sphinx documentation in `docs/` (physics, compilation, parameters, usage), built on Read the Docs ([#9](https://github.com/jhardenberg/rbsolve/pull/9)).
- **NetCDF output:** New option `NETCDF_OUTPUT` writes all fields to compressed NetCDF4 files, with a new file every `nsnc` steps; `inicond` writes `rb_0000000.nc` and the solver restarts from these files. Requires NetCDF-Fortran ([#8](https://github.com/jhardenberg/rbsolve/pull/8)).
- **Pressure output:** The pressure field is saved only when `SAVE_PRESSURE` is defined ([#8](https://github.com/jhardenberg/rbsolve/pull/8)).
- **Run length:** `ttot` is the absolute step number at which the run stops, not the number of steps of the current run ([#8](https://github.com/jhardenberg/rbsolve/pull/8)).
- **Recent gfortran:** The code compiles with current gfortran versions using `-std=legacy` ([`2fffa12`](https://github.com/jhardenberg/rbsolve/commit/2fffa12), [`d7aab1b`](https://github.com/jhardenberg/rbsolve/commit/d7aab1b)).

## [v1.1.0](https://github.com/jhardenberg/rbsolve/releases/tag/v1.1.0) — 2022-02-15

First tagged release. Earlier history is in the Git log.
