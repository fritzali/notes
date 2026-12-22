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
| `analysis.py` | prints a summary of one or several runs and draws their plots |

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

### 5. Analysis

`analysis.py` replaces the notebook for routine checks and needs only `numpy`, `scipy` and
`matplotlib`. It takes one or several run directories:

```
python analysis.py .
python analysis.py . ../Tracer_Test/BH_VISC_RAD_HD_TRC_COMP_ADV_BND
python analysis.py . --print
```

The first writes `summary.txt` and `plots/` into the run directory. The second puts both runs side
by side, overlays the plots and writes to `comparison/` in the shared parent directory of the runs.
The third only prints the summary and writes nothing.

Runs are always sorted by name, so their order in the command does not matter. Both `v1.0 v1.1` and
`v1.1 v1.0` write to `comparison/v1.0_v1.1/`.

| Option | Effect |
|---|---|
| `--print` | print the summary only, no files and no plots |
| `--tmax T` | ignore outputs after `T`, to compare runs of different length |
| `--steady T` | start the averages at `T` instead of using the relaxation test |
| `--out DIR` | write to another directory |
| `--rebuild` | reduce all outputs again |

Grid, parameters, times and variables are read from the files of the run. Each output is reduced
once and kept in `analysis_series.npz`, so later calls take seconds. What a run does not provide is
listed as not available together with the reason, and the rest is still computed.

The disk is where the tracer is above 0.5. For older runs, whose tracer is not advected, the
classifier is used in the same way. The notebooks weight with the classifier itself, which is small
but not zero in the corona. Thin gas near the pole then dominates their H/R, which is 1.4 to 2.4
times the value given here. Rates come from `budget.out` if all given runs have one, and from the
cell centers otherwise. The averages start once disk mass, radiation energy, accretion rate and
luminosity have relaxed. A run that has not relaxed is marked, and its last 20 percent are used.

New diagnostics are single functions, which appear in the summary and the plots on their own:

```
@reducer
def reduce_speed(F, run):
    return dict(v_max=np.abs(F['vx1']).max())

@diagnostic('Speed')
def speed_rows(run):
    yield 'largest radial speed', *run.mean(run.uniform('v_max')), 'c'

@figure('speed', lambda n: (8.0, 3.0))
def plot_speed(runs, fig):
    ax = fig.subplots()
    panel(ax, runs, lambda r: (r.tu, r.uniform('v_max')), 'Largest Radial Speed', r'$v\ /\ c$')
    time_axes([ax], runs)
```

A reducer turns one output into numbers or radial profiles, a diagnostic gives rows with name,
value, error and unit, and a figure draws one image for all runs. Only the new series is computed
when a reducer is added or changed.
