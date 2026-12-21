## PLUTO Baseline

This directory holds version 1.0 of the radiation run, the exact setup the new project starts
from. It is the `BH_VISC_RAD_HD_TRC_COMP_ADV_BND` run of `../Tracer_Test/` with the DiskFraction
classifier removed and a budget output added. Viscosity and opacities follow the advected tracer,
which is set to 1 in the disk material supplied at the outer boundary and to 0 in other inflow.

Later versions count up by one decimal for every change of the setup, so the next one is 1.1. A
change of the geometry, like the half plane or equatorial runs, starts version 2.0.

### Contents

| File | Purpose |
|---|---|
| `init.c` `definitions.h` `modifications.h` | setup with the budget counters, classifier removed |
| `visc_nu.c` `userdef_output.c` `flag_shock.c` | viscosity and output variables, `diskfrac` removed |
| `rhs.c` `update_stage.c` | tracer patch of `../Tracer_Test/Patch/`, mass through the radial faces |
| `rad_rhs.c` | PLUTO radiation fluxes with the radiation energy through the radial faces |
| `rad_step.c` | implicit radiation step with the gas energy given to the radiation |
| `pluto.ini` | run settings, `tstop` set to `50000.0` |
| `makefile` | uses `PLUTO_DIR = ../PLUTO`, the local copies come first in `VPATH` |
| `bind.sh` | pins each MPI process to a chosen logical CPU |

### 1. Changes

All classifier code is gone, which is `DiskFraction()`, the reference profiles with their
smoothing, `diskfrac.out` with saving and restoring on restart, `SeedTracer()` and the `diskfrac`
output. The initial radiation field uses the tracer instead, which gives the same cells. The
solution is therefore unchanged, and the test below gives bitwise the same data as BND.

`Analysis()` still runs every step, but now only sums the viscous heating. All other terms are
summed where PLUTO computes them. Each process keeps its own sums, which are combined only once
per output, so no global reduction runs every step anymore.

### 2. Budget Output

`budget.out` gets one line per output with the sums since the previous output. All values are in
code units, integrated over the interval and over the grid, which is one hemisphere per radian in
azimuth like the PLUTO cell volumes, so full sphere values need a factor of 4π.

| Column | Quantity |
|---|---|
| 1, 2 | start and end of the interval |
| 3 | mass through the inner face, positive inward |
| 4 | mass through the outer face, positive outward |
| 5 | radiation energy through the inner face, positive inward |
| 6 | radiation energy through the outer face, positive outward |
| 7 | mass added by the density floor |
| 8 | gas energy added by the density floor |
| 9 | gas energy added by the temperature floor |
| 10 | viscous heating |
| 11 | gas energy given to the radiation in the implicit step |

The face fluxes are taken from the flux arrays of the solver and the floor terms where the floor
is applied, each with the weight of its stage in the RK2 update. With them, the change of the
total mass between two outputs is exactly

```
dM = - M_in - M_out + M_floor
```

Column 6 divided by the interval is the luminosity through the outer face. The viscous heating is
computed from the cell center velocities with central differences, so it estimates the heating
of the flow but is not the exact dissipation of the scheme.

> *The first line covers the interval from 0 to 0 and holds the floor applied to the initial
state before the first output. After a restart, the lines continue from the restart time.*

### 3. Run

Build and start the run as for the other setups:

```
make
mpirun -np 16 ./bind.sh ./pluto
```

### 4. Test

The setup was built serially and run to t = 4 with an output every 1 t_g, once as BND and once as
the baseline.

| Check | Result |
|---|---|
| fluid, radiation and tracer variables against BND | bitwise identical at all 5 outputs |
| tracer range | 0 to 1 |
| mass budget against the change of total mass | closes to 5 × 10⁻¹⁰ |
| same with the density floor raised to 10⁻⁴ | closes to 5 × 10⁻¹⁰ with a floor term of 10⁻⁵ |
| serial wall time | 35.0 s against 37.7 s for BND |
