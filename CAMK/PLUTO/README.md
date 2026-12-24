## PLUTO

This directory holds all simulations with the PLUTO code. This file explains how to install and use
it, and describes a bug that affects tracers in runs with radiation, as well as how to fix it.

### Contents

| Folder | Purpose |
|---|---|
| `PLUTO/` | source code and documentation of PLUTO 4.4 Patch 4 |
| `Test_Problems/` | first runs of the PLUTO test problems |
| `Simulation_Main/` | internship runs of the disk around the black hole and their analysis |
| `FINAL/` | final high resolution setup with radiation, used for the report |
| `Scaling_Test/` | run time against the number of processes, cluster and cloud estimates |
| `Tracer_Test/` | fix for the tracer in radiation runs and the runs that test it |
| `BASELINE/` | cleaned up last setup, handoff to the independent project |
| `environment.yaml` | Python environment for the analysis |

### Setup

1. Download the current release from the [PLUTO](https://plutocode.ph.unito.it/) website.
2. Unpack the archive in the desired location:

   <pre>tar -xvf <i>archive</i>.tar.gz</pre>

3. Point to the PLUTO directory in the shell configuration file like `~/.bashrc` or `~/.zshrc` with
   this line:

   <pre>export PLUTO_DIR=<i>path</i>/PLUTO</pre>

4. Add shortcuts for the setup script and for parallel runs to the same file:

   ```
   alias plutosetup='python $PLUTO_DIR/setup.py'

   plutorun() {
     touch pluto.0.log
     mpirun -np 6 ./pluto "$@" > /dev/null 2>&1 &
     tail -f --pid=$! pluto.0.log
   }
   ```

> *The first one opens the setup script, the second one starts the compiled run in the current
> directory with six processes and follows its log. This is a good default for a consumer processor
> with eight physical cores.*

### Run

1. Copy `init.c` `pluto.ini` `definitions.h` from a similar problem to the working directory.
2. Run `plutosetup` to change the settings and create the makefile. Choose `Linux.gcc.defs` for a
   single process or `Linux.mpicc.defs` for parallel runs.
3. Compile the code with `make` in the working directory.
4. Start the run with `plutorun` afterwards.

To change a file of PLUTO for one run only, copy it to the working directory and edit it there. The
makefile prefers local files over the originals, so the installation itself stays unchanged.

> *If the compiler does not find the random number functions, insert `#define _XOPEN_SOURCE 700` at
> the very top of `$PLUTO_DIR/Src/Math_Tools/math_random.c` before the first include statement.*

### Environment

| Command | Purpose |
|---|---|
| `mamba env create -f environment.yaml` | create the environment |
| `mamba env update -f environment.yaml --prune` | update it after changes |
| `mamba activate pluto` | activate it |

---

> [!CAUTION]
> PLUTO 4.4 Patch 4 never advects passive scalars when nonrelativistic radiation is enabled with HD
> or MHD physics. The tracer in the `BH_VISC_RAD_HD_TRC*` runs of the internship only follows the
> density changes and does not show where disk material went. Runs without radiation are not
> affected. The fix is described below and tested in the `Tracer_Test` directory.

### Tracer Bug

#### Symptom

The tracer starts at one in the disk and at zero in the corona, but stays in its initial wedge and
does not move with the flow. The conserved product of density and tracer is constant in every cell,
so the tracer only changes when the density does. In some cells it even rises above one, which an
advected quantity cannot do. For this reason the internship runs with radiation used the
DiskFraction classifier to separate disk and corona.

#### Cause

PLUTO stores the variables in the order fluid, radiation, scalars. The hydrodynamic step must leave
the radiation variables to a separate step, so `Src/Radiation/radiation.h` defines a restricted
loop:

```
#define NMHD_LOOP(n) for ((n) = ENR; (n)--; )
```

It covers only the variables before the radiation energy `ENR` and therefore also skips the scalars
behind it. The loop is used in two files:

| File | Use |
|---|---|
| `Src/MHD/rhs.c` | computes the update from the fluxes, also for HD, in four places |
| `Src/Time_Stepping/update_stage.c` | adds the update to the cells |

The tracer fluxes themselves are computed correctly, but never applied.

> *gPLUTO stores the scalars before the radiation variables and does not have this bug. The
> relativistic radiation modules of PLUTO 4.4 loop over all variables and are not affected either.*

#### Fix

The loop `NSCL_LOOP` already exists in PLUTO and covers exactly the passive scalars. In `rhs.c` it
follows each of the four restricted loops with the same expression, for example:

```
NMHD_LOOP(nv) rhs[i][nv] = -dtdV*(fA[i][nv] - fA[i-1][nv]);
NSCL_LOOP(nv) rhs[i][nv] = -dtdV*(fA[i][nv] - fA[i-1][nv]);
```

In `update_stage.c` it is added after the fluid update inside the cell loop:

```
#if RADIATION_NR
NSCL_LOOP(nv) Uc[k][j][i][nv] += sweep.rhs[*ip][nv];
#endif
```

With a single tracer, `definitions.h` must also set `USE_CMA NO` for this to work. Consistent
multifluid advection divides each tracer flux by the sum of all tracers, which only makes sense for
several tracers that are mass fractions. With a single one, this divides zero by zero wherever the
tracer vanishes. The internship runs with radiation had the option enabled and only never failed
because the bug discarded these fluxes.

#### Test

The `FINAL` setup was run for two gravitational times, once in its original form and once with the
fix:

| Quantity | Original | Fixed |
|---|---:|---:|
| largest relative change of density times tracer | rounding error | 0.17 |
| cells newly reached by the tracer | 0 | 386 |
| largest tracer value | 1.21 | 1 |
| difference in fluid and radiation variables | none | none |

The fix changes only the tracer as long as nothing else depends on it. Magnetic runs and several
tracers at once were not tested, but go through the same lines.

#### Outcome

The patched files are kept in `Tracer_Test/Patch/` and used by the makefiles of the runs there. With
the fix, the outer boundary also has to set the tracer of the gas that flows in. The run with both
changes reaches the same steady state as the classifier run within a few percent, as shown in the
[`Tracer_Test`](Tracer_Test) directory.

> The bug was reported upstream in December 2026 and is reportedly fixed, but the public release is
still 4.4 Patch 4 at the time of writing.
