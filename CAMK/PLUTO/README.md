## PLUTO

This directory documents the installation and basic usage of the PLUTO code.

### Setup

1. Download the current release here: [The PLUTO Code for Astrophysical GasDynamics](https://plutocode.ph.unito.it/)
2. Unpack the archive in the desired location: <code>tar -xvf <i>patch</i>.tar.gz</code>
3. Change the environment variable in your shell configuration file like `~/.bashrc` or `~/.zshrc` to point at your PLUTO version directory: <code>export PLUTO_DIR=/<i>install</i>/<i>location</i>/PLUTO</i></code>
4. Modify the same file to include some useful shortcuts for running the setup script and multicore runs:
   
   ```alias plutosetup='python $PLUTO_DIR/setup.py'```
   
   ```
   plutorun() {
     touch pluto.0.log
     mpirun -np 6 ./pluto "$@" > /dev/null 2>&1 &
     tail -f --pid=$! pluto.0.log
   }
   ```

> *The former of these compiles your run, while latter uses six parallel processes for the run specified in the `./pluto` executable located in the current directory. This is a good default for a processor with eight physical cores on consumer grade hardware.*

### Run

1. For a basic simulation, you must copy the following files to your working directory: `init.c`, `pluto.ini`, `definitions.h`
2. Only `definitions.h` is ever modified in the working directory, other changes are made directly in the PLUTO source.
3. Once complete, we can now modify settings via the interactive `plutosetup` script and generate our makefile by choosing:
   - `Linux.gcc.defs` for single core compilation
   - `Linux.mpicc.defs` for multi core compilation
5. To compile the code, in the working directory run: `make`

> *I ran into a problem here, where `drand` could not be called and the compiler suggested `srand` instead. To fix this, I inserted `#define _XOPEN_SOURCE 700` into `$PLUTO_DIR/Src/Math_Tools/math_random.c*` at the very top before the `#include "pluto.h"` statement.*

5. Finally, run the executable: `plutorun`

### Environment

1. Create: `mamba env create -f environment.yaml`
2. Update: `mamba env update -f environment.yaml --prune`
3. Activate: `mamba activate pluto`

### Passive Tracer With Radiation

> [!WARNING]
> In PLUTO 4.4 patch 4, passive scalars are never advected when nonrelativistic radiation is enabled (`RADIATION_NEWTON_NR_RAD` with HD or MHD). The tracer in the `BH_VISC_RAD_HD_TRC*` runs only follows the density changes and does not show where disk material went. Runs without radiation are not affected.

#### Symptom

The tracer starts at 1 in the disk and 0 in the corona, but in the radiation runs it stays in its initial wedge and does not move with the flow. In some cells it rises above 1, which a passively advected quantity cannot do. The conserved tracer density `rho*q` stays constant in every cell, so the tracer only changes as `q = q0*rho0/rho` when the density changes. For this reason the DiskFraction classifier was used to separate disk and corona material in the radiation runs.

#### Cause

PLUTO stores the variables in the order fluid, radiation, scalars. For HD with radiation this is density, momenta and energy at indices 0 to 4, radiation energy and flux at 5 to 8, and the tracer at 9. The hydrodynamic step must leave the radiation variables to the separate radiation substep, so `Src/Radiation/radiation.h` defines a restricted loop:

```c
#define NMHD_LOOP(n) for ((n) = ENR; (n)--; )
```

This covers only indices below `ENR`, which also excludes the tracer. The loop is used in two places when `RADIATION_NR` is set:

1. `Src/MHD/rhs.c`, which HD also uses, builds the update from the flux differences with `NMHD_LOOP` at four places: Cartesian geometry and each of the three directions in curvilinear geometry.
2. `Src/Time_Stepping/update_stage.c` adds the update to the cells with `NMHD_LOOP` instead of `NVAR_LOOP`.

`AdvectFlux` in `Src/adv_flux.c` still computes the correct tracer fluxes, but they are never applied. The radiation substep clears the update for all variables and only fills in the radiation entries, so it does not change the scalars either.

> *gPLUTO stores the scalars before the radiation variables and loops over both fluid and scalars, so it does not have this bug. The relativistic radiation modules in PLUTO 4.4 loop over all variables and are not affected either.*

#### Second Issue With CMA

All radiation configurations here set `USE_CMA YES`: `RADIATION_TEMPLATE`, the three `BH_VISC_RAD_HD_TRC*` runs, `FINAL` and `Scaling_Test`. Consistent Multifluid Advection divides each tracer flux by the sum of all tracers, which only makes sense for several tracers that are mass fractions. With a single tracer the sum is the tracer itself, so the flux becomes 0/0 where the tracer is zero and equals the mass flux everywhere else. The bug above discarded these NaN fluxes, which is why the runs never failed. With the fix applied and CMA left on, the run stops with a NaN at step 0 next to the polar axis. With one tracer, `USE_CMA` must be `NO`.

#### Fix

In `Src/MHD/rhs.c`, a matching scalar loop follows each of the four restricted loops:

```c
#if RADIATION
NMHD_LOOP(nv) rhs[i][nv] = -dtdV*(fA[i][nv] - fA[i-1][nv]);
NSCL_LOOP(nv) rhs[i][nv] = -dtdV*(fA[i][nv] - fA[i-1][nv]);
```

In `Src/Time_Stepping/update_stage.c`, the scalar update is added after the fluid update inside the cell loop:

```c
#if RADIATION_NR
NSCL_LOOP(nv) Uc[k][j][i][nv] += sweep.rhs[*ip][nv];
#endif
```

`NSCL_LOOP` already exists in `pluto.h` and covers exactly the passive scalars, so the radiation variables are still handled only by the radiation substep. In `definitions.h`, set `USE_CMA` to `NO`.

#### Verification

The `FINAL` setup was run serially on its 120 by 90 grid to a time of 2, which takes 333 steps, once unpatched with CMA on and once patched with CMA off.

| Quantity | Unpatched | Patched |
|---|---|---|
| Cells where density changed | 99.99 % | 99.99 % |
| Largest relative change of `rho*q` | 8.9e-15 | 0.17 |
| Cells with zero tracer at start and positive tracer at end | 0 | 386 |
| Tracer range at the end | 0 to 1.21 | 0 to 1 |
| Difference in fluid and radiation variables | none | none |

The patch changes only the tracer. Parallel runs, MHD with radiation and several tracers were not tested, but they go through the same patched lines.
