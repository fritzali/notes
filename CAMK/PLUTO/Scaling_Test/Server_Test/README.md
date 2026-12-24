## PLUTO Server Test

This directory repeats the scaling test of the directory above with the fixed tracer, on a laptop, a
cloud machine and a CAMK workstation. The results compare the speed of the processors, show the
parallel scaling on equal cores and give the basis for a cloud computing budget.

As in the original test, each run restarts from the steady state at 40000 gravitational times and
advances by 10 gravitational times, so all timings can be compared directly.

### Contents

| File | Purpose |
|---|---|
| `init.c` `definitions.h` `modifications.h` | setup, absorption follows the tracer |
| `visc_nu.c` `userdef_output.c` `flag_shock.c` | viscosity, output variables and shock flags |
| `rhs.c` `update_stage.c` `rad_step.c` | changed PLUTO files, the first two with the tracer fix |
| `pluto.ini` `makefile` | run settings and build |
| `pluto_long.ini` | settings for a full run |
| `bind.sh` | pins each MPI process to one CPU |
| `run_scaling.sh` | runs the test for a list of process counts and records the wall times |
| `scaling.py` | evaluates the timings and computes the budget |
| `results_laptop/` | one process on the laptop |
| `results_azure/` | one process on an Azure cloud machine |
| `results_pepi_tmp/` | full series on the workstation, local disk |
| `results_pepi_home/` | full series on the workstation, network home directory |

### Setup

The setup is the one of [`FINAL`](../../FINAL) with the tracer fix from the
[`Tracer_Test`](../../Tracer_Test) directory. The tracer of the older runs never moved, so after the
restart it is set once from the DiskFraction classifier. The classifier is otherwise only written as
an output variable for comparison.

The restart needs these files of the `BH_VISC_RAD_HD_TRC_COMP_FIX` run, which exist only locally:

```
data.2600.dbl  restart.out  dbl.out  diskfrac.out  grid.out
```

With them in this directory, the code is compiled as usual:

<pre>
make PLUTO_DIR=<i>path</i>
</pre>

The installation has to be PLUTO 4.4 Patch 4 because the changed files are copies from this version.

### Machines

| Machine | Processor | Physical Cores |
|---|---|---|
| Laptop | AMD Ryzen AI 7 350 (Zen 5) | 4 fast and 4 compact |
| Azure | AMD EPYC 9V74 (Zen 4) | 1 uniform |
| Workstation | AMD Ryzen 9 5950X (Zen 3) | 16 uniform |

The Azure processor is of the same generation as the `c7a` instances of AWS, so its speed is used
for the budget. The full hardware information is in the `hardware.txt` file of each results
directory.

### Run

The laptop and the cloud machine only ran a single process, the workstation the full series:

```
NPS="1" REPEAT=2 ./run_scaling.sh
NPS="1 2 4 8 12 16" REPEAT=2 ./run_scaling.sh
```

The timings are written to `results/` and the directory is renamed afterwards. The evaluation of a
full series prints all tables and draws plots:

<pre>
python scaling.py <i>directory</i>
</pre>

### Results

The faster of two repetitions counts. On the local disk they agree within about 3 percent for every
process count.

#### Speed

| Machine | Seconds (One Process) | Relative Speed |
|---|---:|---:|
| Laptop | 57.5 | 1.00 |
| Workstation | 77.2 | 0.75 |
| Azure | 97.1 | 0.59 |

The same test took 113.1 seconds on the laptop with the original setup. The classifier, evaluated in
every cell for viscosity and opacities, therefore cost about half of the run time, which the fixed
tracer saves.

#### Scaling

The series on the local disk of the workstation, with hours for a run of 40000 gravitational times:

| Processes | Seconds | Speedup | Efficiency | Wall Hours | Core Hours |
|---:|---:|---:|---:|---:|---:|
| 1 | 77.2 | 1.00 | 1.00 | 85.7 | 85.7 |
| 2 | 39.7 | 1.94 | 0.97 | 44.1 | 88.2 |
| 4 | 21.1 | 3.66 | 0.91 | 23.4 | 93.8 |
| 8 | 11.5 | 6.72 | 0.84 | 12.8 | 102.0 |
| 12 | 8.6 | 8.95 | 0.75 | 9.6 | 114.9 |
| 16 | 7.1 | 10.81 | 0.68 | 7.9 | 126.9 |

![Speedup and parallel efficiency](results_pepi_tmp/scaling.png)

A fit of Amdahl's law gives a share of 3 percent of each step that does not get faster with more
processes. This is close to the original setup, so the fix does not change the parallel behavior.

> *The series in the network home directory was disturbed by load on the shared machine and its file
> server. Short timings on a shared machine should therefore run on its local disk.*

### Budget

This is a first estimate for an application for AWS cloud credits. It starts from the speed measured
on Azure and assumes:

- cores that are 15 percent slower than measured
- twice the share of each step that does not get faster with more processes
- runs of 50000 gravitational times out to 300 gravitational radii
- shorter magnetic runs, and a pilot that is also smaller
- 40 percent more for repeated or failed runs

| Item | Processes | Core Hours per Run | Runs | Cost (USD) |
|---|---:|---:|---:|---:|
| quarter plane, low resolution tests | 8 | 110 | 8 | 100 |
| quarter plane, production | 16 | 480 | 16 | 600 |
| both hemispheres | 32 | 1600 | 6 | 800 |
| equatorial plane | 32 | 1400 | 8 | 900 |
| resolution check | 48 | 5500 | 2 | 900 |
| magnetic fields, both hemispheres | 64 | 4400 | 3 | 1000 |
| three dimensional pilot | 192 | 15000 | 1 | 900 |
| storage, data transfer and setup | | | | 1200 |
| contingency of 20 percent | | | | 1300 |
| **total** | | | | **7700** |

![Wall time and cost of the budget](results_pepi_tmp/budget.png)

All assumptions and prices are set in `scaling.py` and can be changed there.
