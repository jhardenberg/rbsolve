#!/bin/bash
#SBATCH --job-name=rbbench
#SBATCH --partition=felipe
#SBATCH --nodes=1
#SBATCH --ntasks=12
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=rbbench_%j.log

# Speed benchmark for rbsolve.
#
# Builds the solver from this checkout in a scratch directory (the
# checkout itself is not modified), runs a fixed 3D rotating convection
# case and reports the wall time per step.
#
# Case: 192x129x192 grid, no-slip walls, Ra=1e7, Pr=0.71, rotation
# Omegay=2000 with a sin(z) pattern, Lx=Lz=2pi, dt=2.5e-7,
# started from the random initial condition of inicond. No output is
# written during the timed steps.
#
# Usage, from the top of the repository:
#     sbatch tests/benchmark.sh            # 12 processes on felipe
#     sbatch -n 24 tests/benchmark.sh      # another process count
#     sbatch -p batch tests/benchmark.sh   # another partition
#     NP=4 tests/benchmark.sh              # without Slurm
#
# Settings (environment variables):
#     NP     number of MPI processes (default: Slurm tasks, else 12)
#     STEPS  number of time steps per run (default 200)
#     REPS   number of repetitions (default 3)
#
# The time per step is measured between step 20 and the last step, so
# that startup and FFT planning are excluded. The result of each run is
# appended to build/bench/results.txt. The energies at the last step
# are reported too: a code change meant only to speed things up should
# leave them unchanged.

set -e

NP=${NP:-${SLURM_NTASKS:-12}}
STEPS=${STEPS:-200}
REPS=${REPS:-3}
SKIP=20

# Top of the repository: where the job was submitted, or relative to
# this script when it is run directly
if [ -n "$SLURM_SUBMIT_DIR" ]; then
    REPO=$SLURM_SUBMIT_DIR
else
    REPO=$(cd "$(dirname "$0")/.." && pwd)
fi
if [ ! -f "$REPO/src/rules.mk" ]; then
    echo "Cannot find src/rules.mk in $REPO: run this from the top of the repository"
    exit 1
fi

COMMIT=$(git -C "$REPO" rev-parse --short HEAD 2>/dev/null || echo unknown)
if [ "$COMMIT" != unknown ] && [ -n "$(git -C "$REPO" status --porcelain -- src tools 2>/dev/null)" ]; then
    COMMIT="$COMMIT+local"
fi

BENCH=$REPO/build/bench
WORK=$BENCH/$(date +%Y%m%d_%H%M%S)_${SLURM_JOB_ID:-$$}
RESULTS=$BENCH/results.txt
mkdir -p "$WORK/run"
cp -r "$REPO/src" "$REPO/tools" "$WORK/"

echo "rbsolve benchmark: commit $COMMIT, $NP processes, $STEPS steps, $REPS runs, host $(hostname)"
echo "Working directory: $WORK"

# 1. Configure the case
cd "$WORK/src"
sed -i 's/parameter *(Nx=.*)/parameter (Nx=192,Ny=129,Nz=192)/' param.h
sed -i 's/parameter *(kx=.*)/parameter (kx=154,kz=154)/' param.h
sed -i "/^#else/,/^#endif/ s/parameter  *(NPROC=[0-9]*)/parameter  (NPROC=$NP)/" param.h
grep -q "parameter  (NPROC=$NP)" param.h || { echo "Could not set NPROC in param.h"; exit 1; }

sed -i 's/^!-#define ROTATION_PATTERN_Y/#define ROTATION_PATTERN_Y/' config.h
grep -q '^#define ROTATION_PATTERN_Y' config.h || { echo "Could not enable ROTATION_PATTERN_Y in config.h"; exit 1; }
for opt in FREE_SLIP_TOP FREE_SLIP_BOTTOM SALINITY; do
    if grep -q "^#define $opt" config.h; then
        echo "config.h defines $opt: the benchmark expects the default configuration"
        exit 1
    fi
done
grep -q '^#define NETCDF_OUTPUT' config.h || { echo "The benchmark needs NETCDF_OUTPUT in config.h"; exit 1; }

sed -e 's/^\( *\)dt=[^!]*/\1dt=2.5e-7     /' \
    -e 's/^\( *\)cflmax=[^!]*/\1cflmax=0.d0 /' \
    -e "s/^\( *\)ttot=[^!]*/\1ttot=$STEPS  /" \
    -e 's/^\( *\)nsave=[^!]*/\1nsave=100000000  /' \
    -e 's/^\( *\)nsnc=[^!]*/\1nsnc=100000000  /' \
    -e 's/^\( *\)Lx=[^!]*/\1Lx=6.2831853072  /' \
    -e 's/^\( *\)Lz=[^!]*/\1Lz=6.2831853072  /' \
    -e 's/^\( *\)Ra=[^!]*/\1Ra=1e7  /' \
    -e 's/^\( *\)Pr=[^!]*/\1Pr=0.71d0  /' \
    -e 's/^\( *\)Omegay=[^!]*/\1Omegay=2000.d0  /' \
    -e 's/^\( *\)Omegaz=[^!]*/\1Omegaz=0.d0  /' \
    param_namelist > "$WORK/run/param_namelist"

# 2. Build
echo "Building inicond and rb"
make inicond rb > "$WORK/make.log" 2>&1 || { tail -20 "$WORK/make.log"; echo "Build failed, see $WORK/make.log"; exit 1; }

# 3. Initial condition and rotation pattern -sin(2 pi z/Lz), uniform in x
cd "$WORK/run"
awk 'BEGIN { nx=192; nz=192; pi=atan2(0,-1);
             for (k=0; k<nz; k++) { v=-sin(2*pi*k/nz);
               for (i=0; i<nx; i++) printf "%.15e\n", v } }' > rotation_pattern_y.dat
"$WORK/src/inicond" > inicond.log 2>&1 || { tail -5 inicond.log; echo "inicond failed"; exit 1; }
cp nrec.d nrec.d.start

# 4. Timed runs
ulimit -s unlimited 2>/dev/null || true
MPIRUN=${MPIRUN:-mpirun -n $NP}
best=""
for rep in $(seq 1 "$REPS"); do
    cp nrec.d.start nrec.d
    $MPIRUN "$WORK/src/rb" 2> rb_$rep.err | while IFS= read -r line; do
        printf '%s %s\n' "$(date +%s.%N)" "$line"
    done > rb_$rep.log

    res=$(awk -v skip=$SKIP -v last="$STEPS" '
        $4=="CFL:" && $2==skip { t0=$1 }
        $4=="CFL:" && $2==last { t1=$1; ene=$9" "$10" "$11 }
        END { if (t0 && t1) printf "%.4f %s", (t1-t0)/(last-skip), ene }' rb_$rep.log)
    if [ -z "$res" ]; then
        echo "Run $rep did not reach step $STEPS, see $WORK/run/rb_$rep.log and rb_$rep.err"
        exit 1
    fi
    sps=${res%% *}
    ene=${res#* }
    echo "Run $rep: $sps s/step   energies at step $STEPS: $ene"
    echo "$(date +%Y-%m-%dT%H:%M:%S) host=$(hostname) commit=$COMMIT np=$NP steps=$STEPS s_per_step=$sps ene=\"$ene\"" >> "$RESULTS"
    if [ -z "$best" ] || awk -v a="$sps" -v b="$best" 'BEGIN { exit !(a<b) }'; then
        best=$sps
    fi
done

# The initial condition is large and can be recreated
rm -f "$WORK"/run/rb_*.nc

echo "Best of $REPS: $best s/step ($NP processes, commit $COMMIT)"
echo "Results appended to $RESULTS"
