## PLUTO

This directory documents the installation and basic usage of the PLUTO code.

### Contents

| Folder | Purpose |
|---|---|
| `Test_Problems/` | first runs of the PLUTO test problems |
| `Simulation_Main/` | internship runs of the disk around the black hole and their analysis |
| `FINAL/` | final high resolution setup with radiation, used for the report |
| `Scaling_Test/` | run time against the number of processes, cluster and cloud estimates |
| `Tracer_Test/` | tracer patch for radiation runs and the runs that test it |
| `environment.yaml` | Python environment for the analysis notebooks |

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

---

> [!CAUTION]
> Passive scalars in PLUTO 4.4 Patch 4 are never advected when nonrelativistic radiation `RADIATION_NEWTON_NR_RAD` is enabled with HD or MHD physics. The tracer in the `BH_VISC_RAD_HD_TRC*` runs only follows the density changes and does not show where disk material went. Runs without radiation are not affected. The fix is described below and tested in `Tracer_Test/`.

### Passive Tracer & Radiation Physics

#### Symptom

The tracer starts at 1 in the disk and 0 in the corona, but in the radiation runs it stays in its initial wedge and does not move with the flow. In some cells it rises above unity, which a passively advected quantity cannot do. The conserved tracer density `rho*q` stays constant in every cell, so the tracer only changes as `q = q0*rho0/rho` when the density changes. For this reason the DiskFraction classifier was used to separate disk and corona material in the radiation runs.

#### Cause

PLUTO stores the variables in the order fluid, radiation, scalars. For HD with radiation this is density, momenta and energy at indices 0 to 4 with radiation energy and flux at 5 to 8 and the tracer at 9 in the array. The hydrodynamic step must leave the radiation variables to the separate radiation substep, so `Src/Radiation/radiation.h` defines a restricted loop:

```
#define NMHD_LOOP(n) for ((n) = ENR; (n)--; )
```

This covers only indices below `ENR` which also excludes the tracer. The loop is used in two places when `RADIATION_NR` is set:

1. `Src/MHD/rhs.c` for MHD which HD also uses, builds the update from the flux differences with `NMHD_LOOP` at four places, in Cartesian geometry and each of the three directions in curvilinear geometry.
2. `Src/Time_Stepping/update_stage.c` adds the update to the cells with `NMHD_LOOP` instead of the `NVAR_LOOP` loop.

`AdvectFlux` in `Src/adv_flux.c` still computes the correct tracer fluxes, but they are never applied. The radiation substep clears the update for all variables and only fills in the radiation entries, so it does not change the scalars either.

> *gPLUTO stores the scalars before the radiation variables and loops over both fluid and scalars, so it does not have this bug. The relativistic radiation modules in PLUTO 4.4 loop over all variables and are not affected either.*

#### Consistent Multifluid Advection

All radiation configurations here set `USE_CMA YES` in the `RADIATION_TEMPLATE` and the three `BH_VISC_RAD_HD_TRC*` runs, as well as `FINAL` and `Scaling_Test` cases. CMA divides each tracer flux by the sum of all tracers, which only makes sense for several tracers that are mass fractions. With a single tracer the sum is the tracer itself, so the flux becomes 0/0 where the tracer is zero and equals the mass flux everywhere else. The bug above discarded these NaN fluxes, which is why the runs never failed. With the fix applied and CMA left on, the run stops with a NaN at step 0 next to the polar axis. One must set `USE_CMA NO` with a single tracer.

#### Fix

In `Src/MHD/rhs.c` a matching scalar loop follows each of the four restricted loops:

```
#if RADIATION
NMHD_LOOP(nv) rhs[i][nv] = -dtdV*(fA[i][nv] - fA[i-1][nv]);
NSCL_LOOP(nv) rhs[i][nv] = -dtdV*(fA[i][nv] - fA[i-1][nv]);
```

In `Src/Time_Stepping/update_stage.c` the scalar update is added after the fluid update inside the cell loop:

```
#if RADIATION_NR
NSCL_LOOP(nv) Uc[k][j][i][nv] += sweep.rhs[*ip][nv];
#endif
```

`NSCL_LOOP` already exists in `pluto.h` and covers exactly the passive scalars, so the radiation variables are still handled only by the radiation substep. In `definitions.h` set `USE_CMA NO` for it to work.

#### Verification

The `FINAL` setup was run serially on its 120 by 90 grid to a time of 2 which takes 333 steps, once unpatched with CMA on and once patched with CMA off.

| Quantity | Unpatched | Patched |
|---|---|---|
| cells where density changed | 99.99 % | 99.99 % |
| largest relative change of `rho*q` | 0.0000000000000089 | 0.17 |
| cells with zero tracer at start and positive tracer at end | 0 | 386 |
| tracer range at the end | 0 ≤ f ≤ 1.21 | 0 ≤ f ≤ 1 |
| difference in fluid and radiation variables | none | none |

The patch changes only the tracer. MPI parallel and magnetic runs, as well as several tracers at once were not tested, but they go through the same patched lines, so they should work without issues.

#### Outcome

The patched files are kept in `Tracer_Test/Patch/` and are picked up by the run makefiles through `VPATH`, so the PLUTO source itself stays unchanged. Once the tracer is advected, it also needs a source at the boundary. With the tracer copied from the last cell at the outer edge, coronal gas flowed in and diluted the disk tracer to about 0.2 by 15000 gravitational times. Setting the tracer to 1 in the supplied disk material and to 0 in other inflow fixes this. With the patch and this boundary, the run reaches the same steady state as the classifier run `HR` within a few percent and relaxes about 4000 gravitational times earlier. The bug was reported upstream in December 2026 and is reportedly fixed, but the public release is still 4.4 Patch 4.
