## PLUTO Baseline

This directory marks the handoff from my internship at CAMK to independent work. It holds the last
setup of the internship, cleaned up and run once more as a reference. The project continues in its
own repository [here](https://github.com/fritzali/disks) and starts from this setup.

The run evolves the inner part of a radiation pressure dominated disk around a black hole of 100
million solar masses with PLUTO 4.4 Patch 4 in axial and equatorial symmetry. Viscosity and
absorption act only in disk material, which is followed by an advected tracer.

### Contents

| File | Purpose |
|---|---|
| `init.c` `definitions.h` `modifications.h` | setup, boundaries, opacities and budget counters |
| `visc_nu.c` `userdef_output.c` `flag_shock.c` | viscosity, output variables and shock flags |
| `rhs.c` `update_stage.c` | PLUTO files, patched to advect the tracer with radiation |
| `rad_rhs.c` `rad_step.c` | PLUTO radiation files with budget counters |
| `pluto.ini` `makefile` | run settings and build |
| `bind.sh` | pins each MPI process to one CPU |
| `analysis.py` | summary and plots of one or several runs |
| `summary.txt` `plots/` | results of the reference run |

### Origin

The setup grew in several steps, which are all kept in this repository:

1. The runs in [`Simulation_Main`](../Simulation_Main) add viscosity, magnetic fields and radiation
   one after another. With radiation the tracer did not move with the gas, so the DiskFraction
   classifier was written to tell disk and corona apart from their physical properties.
2. The high resolution radiation run with this classifier is the main result of the internship. Its
   setup is kept in [`FINAL`](../FINAL) and described in the report and presentation directories.
3. The tracer problem turned out to be a bug in PLUTO. The runs in [`Tracer_Test`](../Tracer_Test)
   fix it, let viscosity and absorption follow the tracer, and set the tracer of the gas that enters
   at the outer boundary. The last reaches the same steady state as the classifier run within a few
   percent.
4. This directory takes the last of these runs, removes the classifier, which is no longer needed,
   and adds the budget output and the analysis script. The physics is unchanged, and a short test
   gave bitwise the same solution.

### Run

<pre>
make PLUTO_DIR=<i>path</i>
mpirun --bind-to none -np 16 ./bind.sh ./pluto
</pre>

The run covers 50000 gravitational times and took about 10 hours with 16 processes on a CAMK
workstation. The full outputs are not part of the repository, which only contains the reduced analyses.

### Budget

`budget.out` gets one line per output with the sums since the previous one in code units. The values
cover one hemisphere per radian in azimuth, so a factor of 4π gives the full sphere.

| Column | Quantity |
|---|---|
| `1` `2` | start and end of the interval |
| `3` `4` | mass through the inner face (inward) and outer face (outward) |
| `5` `6` | radiation energy through the inner face (inward) and outer face (outward) |
| `7` | mass added by the density floor |
| `8` `9` | gas energy added by the density floor and by the temperature floor |
| `10` | viscous heating, estimated from the cell center velocities |
| `11` | gas energy given to the radiation |

All terms except the viscous heating are summed where the solver computes them, so the change of the
total mass follows exactly:

```
dM = - M_in - M_out + M_floor
```

> *The first line holds the floor applied to the initial state.*

### Analysis

```
python analysis.py RUN
python analysis.py RUN_A RUN_B
```

One run gets `summary.txt` and `plots/` in its own directory. Several runs are compared in
`comparison/` next to them. The first call reads all outputs, later ones use the stored series.

| Option | Effect |
|---|---|
| `--print` | print the summary only, write nothing |
| <code>--tmax <i>time</i></code> | ignore outputs after set time |
| <code>--steady <i>time</i></code> | start the averages at the set time instead of using the relaxation test |
| <code>--out <i>path</i></code> | write to another directory at set path |
| `--rebuild` | reduce all outputs again |

Gas counts as disk where the tracer is above one half. New diagnostics are added as single
functions, as described at the top of the script.

### Results

| Quantity | Steady state |
|---|---|
| Accretion Rate (Eddington) | 0.0715 |
| Luminosity (Eddington) | 0.0584 |
| Radiative Efficiency | 0.051 |
| Wave Period (Gravitational Times) | 347 |
| Wave Phase Speed (Light Speed) | 0.0196 |
| H/R (10 Gravitational Radii) | 0.029 |

The averages start after 19100 gravitational times. The disk is in inflow equilibrium out to about
18 gravitational radii, so results further out still depend on the outer boundary. The density floor
adds about 8 percent of the accreted mass.

Two limits of the setup are known and left as they are:

- The scale height is resolved by fewer than two cells at 10 gravitational radii.
- The viscous force uses the arithmetic mean of the density between cells, which can drive thin gas
  next to dense gas to runaway speeds. This most likely disrupts the disk early in the run and
  delays the steady state, which itself is not affected.
