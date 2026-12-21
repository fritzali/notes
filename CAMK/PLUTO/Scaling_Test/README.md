## PLUTO Scaling Test

This directory measures how the run time of the high resolution radiation run
`BH_VISC_RAD_HD_TRC_COMP_FIX` with 120 × 90 cells depends on the number of MPI processes. The
results serve to choose a sensible number of cores for future runs and to estimate the compute time
needed for applications on clusters or cloud platforms.

The test restarts the run from output `2600` at 40000 gravitational times, which lies in the steady
state, and advances it by 10 gravitational times, corresponding to about 1650 steps. All runs
compute exactly the same steps, so their wall times can be compared directly.

### Contents

| File | Purpose |
|---|---|
| `init.c` `definitions.h` `modifications.h` | setup copied unchanged from `../FINAL/` |
| `visc_nu.c` `userdef_output.c` `flag_shock.c` `rad_step.c` | same as above |
| `pluto.ini` | copied from `../FINAL/` with `tstop` set to `40010.0` |
| `makefile` | copied from `../FINAL/` with `PLUTO_DIR` set to the local installation |
| `bind.sh` | pins each MPI process to a chosen logical CPU |
| `run_scaling.sh` | runs the test for a list of process counts and records the wall times |
| `scaling.py` | evaluates the timings, prints two tables and writes both plots |
| `results/` | timings, logs, hardware information and both plots |
| `Server_Test/` | timings of the same test on a laptop, an Azure VM and `pepi`, and the AWS budget |

### 1. Setup

Activate the environment and check that `PLUTO_DIR` points to the PLUTO installation:

```
mamba activate pluto
echo $PLUTO_DIR
chmod +x bind.sh run_scaling.sh
```

Copy the setup files and set the end time of the test:

```
cp ../FINAL/{init.c,definitions.h,modifications.h,visc_nu.c,userdef_output.c} .
cp ../FINAL/{flag_shock.c,rad_step.c,pluto.ini} .
sed -i 's/^tstop .*/tstop             40010.0/' pluto.ini
grep tstop pluto.ini
```

The same end time is set as `T_STOP = 40010.0` in the `scaling.py` script.

Copy the makefile, point it to the local PLUTO installation and compile:

```
cp ../FINAL/makefile .
sed -i "s|^PLUTO_DIR .*|PLUTO_DIR    = $PLUTO_DIR|" makefile
make -j 8
```

The local files `init.c` `flag_shock.c` `userdef_output.c` `visc_nu.c` `rad_step.c` are
compiled instead of their counterparts in the PLUTO source, since the makefile searches the working
directory first. The warnings about `fgets` come from `input_data.c` of PLUTO itself and can be
ignored. If the compilation fails because of a different PLUTO version, the makefile can be
generated anew with `python $PLUTO_DIR/setup.py` and by setting the `Linux.mpicc.defs` option.

### 2. Restart Data

The restart needs the final output of the run, which exists only locally:

```
RUN=../Simulation_Main/BH_VISC_RAD_HD_TRC_COMP_FIX
cp $RUN/data.2600.dbl $RUN/restart.out $RUN/dbl.out $RUN/diskfrac.out $RUN/grid.out .
```

The file `diskfrac.out` restores the state of the classifier. The records are matched by time, so
every repetition of the test starts from the same state, even though each run appends new records.

A single run with one process confirms the restart:

```
mpirun -np 1 --bind-to none ./bind.sh ./pluto -restart 2600 | head -40
grep -E "Restarting|RestoreDiskProfiles|Elapsed" pluto.0.log
```

The log has to show the two lines

```
> Restarting from file #2600 (dbl)
> RestoreDiskProfiles(): restored classifier state at t = 4.0000000000e+04
```

### 3. Hardware

The test was run on a Lenovo IdeaPad 5 Pro with an AMD Ryzen AI 7 350 under Arch Linux with kernel
7.3.7 and Open MPI 5.0.11 versions. The complete hardware information is recorded in the
`results/hardware.txt` log. The processor has 8 cores of two kinds, each with two hardware threads:

| Kind | Maximum clock | Physical cores | Logical CPUs |
|---|---|---|---|
| Zen 5 | 5.1 GHz | 0, 2, 4, 6 | 0, 2, 4, 6, 8, 10, 12, 14 |
| Zen 5c | 3.5 GHz | 1, 3, 5, 7 | 1, 3, 5, 7, 9, 11, 13, 15 |

The layout is shown by the `lscpu -e=CPU,CORE,ONLINE,MAXMHZ` command. Since fast and compact cores alternate,
the default placement of OpenMPI would put the second process on a compact core already. The script
`bind.sh` therefore pins each process explicitly, filling the fast cores first, then the compact
cores and then the second hardware threads:

```
CPUS=(0 2 4 6 1 3 5 7 8 10 12 14 9 11 13 15)
```

On another machine this list has to be adapted to its own core layout.

Before the test, the laptop was plugged in, all other programs were closed and the firmware profile
was set to performance:

```
cat /sys/firmware/acpi/platform_profile_choices
echo performance | sudo tee /sys/firmware/acpi/platform_profile
```

> *A laptop lowers its clock under sustained load when it gets hot, so the test should run on a
> hard surface with nothing else using the processor.*

### 4. Run

The first series uses one process per physical core, the second one adds the second hardware
threads and appends to the same file:

```
NPS="1 2 3 4 5 6 7 8" REPEAT=2 MPIRUN_OPTS="--bind-to none" ./run_scaling.sh
APPEND=1 NPS="12 16" REPEAT=2 MPIRUN_OPTS="--bind-to none --oversubscribe" ./run_scaling.sh
```

The option `--bind-to none` keeps OpenMPI from placing the processes itself, so the placement of
`bind.sh` applies, and `--oversubscribe` allows more processes than physical cores. Each process
count runs twice, and the evaluation uses the faster of the two runs. Both series together took
about 15 minutes.

Every file `results/stdout_np*_*.txt` begins with the placement of its processes, which can be
checked with

```
head -4 results/stdout_np4_1.txt
```

and for four processes shows the logical CPUs 0, 2, 4 and 6.

### 5. Evaluation

```
python scaling.py
```

The script prints a table and writes `results/scaling.png` before printing a second table and writing
`results/extrapolation.png` as described below. The first table has the following columns:

| Column | Meaning |
|---|---|
| `seconds` | wall time of the test, faster of the two repetitions |
| `speedup` | wall time with one process divided by the wall time with `np` processes |
| `efficiency` | speedup divided by the number of processes, where 1 is ideal |
| `s/t_g` | wall seconds per gravitational time |
| `run h` | wall hours for a full run of 40000 gravitational times |
| `core h` | core hours for the same full run |

### 6. Results

The two repetitions agree within 0.3 percent for every process count.

|  np | seconds | speedup | efficiency | s/t_g | run h | core h |
|---:|---:|---:|---:|---:|---:|---:|
|   1 | 113.1 | 1.00 | 1.00 | 11.31 | 125.7 | 125.7 |
|   2 |  58.1 | 1.95 | 0.97 |  5.81 |  64.5 | 129.0 |
|   3 |  39.6 | 2.86 | 0.95 |  3.96 |  44.0 | 132.0 |
|   4 |  30.7 | 3.69 | 0.92 |  3.07 |  34.1 | 136.3 |
|   5 |  34.4 | 3.29 | 0.66 |  3.44 |  38.2 | 191.1 |
|   6 |  29.0 | 3.90 | 0.65 |  2.90 |  32.2 | 193.3 |
|   7 |  25.3 | 4.46 | 0.64 |  2.53 |  28.2 | 197.1 |
|   8 |  22.6 | 5.02 | 0.63 |  2.25 |  25.1 | 200.4 |
|  12 |  17.2 | 6.59 | 0.55 |  1.72 |  19.1 | 228.8 |
|  16 |  18.6 | 6.07 | 0.38 |  1.86 |  20.7 | 331.4 |

![Speedup and parallel efficiency](results/scaling.png)

The left panel shows the speedup against the number of processes, both on logarithmic axes, with
the ideal speedup as a dashed line. The right panel shows the parallel efficiency.

#### Fast Cores

From one to four processes on the fast cores the run scales almost ideally, with an efficiency of
0.92 at four processes. For this grid the communication between processes is negligible at these
process counts.

#### Compact Cores

With five processes the run is slower than with four. The grid is divided into equal parts and every
step waits for the slowest part, which from the fifth process on runs on a compact core. The compact
cores reach 3.51 GHz compared with 5.09 GHz, so they need about 1.45 times as long for the same
work. This predicts about 33 seconds for five processes, close to the measured 34.4 seconds, and
about 20.5 seconds for eight processes compared with the measured 22.6 seconds. Between five and
eight processes the run therefore scales well, but at the speed of the compact cores. The drop in
efficiency is a property of this processor and not of PLUTO.

#### Hardware Threads

Twelve processes give the shortest wall time of 17.2 seconds, since the second hardware threads use
capacity left idle on the cores. With sixteen processes the threads compete for the cores and the
run becomes slower again.

#### Full Laptop Runs

| Processes | Wall Time for 40000 Gravitational Times | Remarks |
|---|---|---|
| 4 | about 34 hours | most efficient, the laptop remains usable |
| 8 | about 25 hours | all physical cores |
| 12 | about 19 hours | shortest wall time, the laptop is fully loaded |

For comparison, the production run itself took about 16 hours on 12 processes of the machine it ran
on. The estimates use the time step of the steady state of about 0.006 gravitational times,
close to the average over the whole run, and should hold within about 20 percent.

#### Compute Estimates 

| Quantity | Estimate |
|---|---|
| one run of this resolution and length on fast cores | 125 to 135 core hours |
| comparable two dimensional run on typical cluster cores | 150 to 250 core hours |
| run over the half polar range with twice the cells | 300 to 500 core hours |
| calibration plan with iterations, resolution study and repetitions | a few thousand core hours |

Cluster cores are usually somewhat slower than the fast cores of this laptop, which the second row
accounts for. Since a cluster node has identical cores, the efficiency there should remain high
beyond four processes, but where it drops for this grid has to be measured on the target system
with 8 as well as 16 and 32 processes. The laptop cannot show this because of its two kinds of cores.

> *These numbers are meant to support requests for compute time. The production run of 6.7 million
> steps, which took about 16 hours on 12 processes, serves as the main evidence, the test confirms
> the cost per gravitational time, and a short repetition on the target system confirms the
> absolute times.*

#### Extrapolation

The second plot carries the measured cost over to other runs and larger numbers of processes. All
estimates are for runs of 50000 gravitational times, the length of the LR production run. The
estimate uses the Amdahl law, in which a fixed share of each step does not get faster with more
processes:

```
wall time with n processes = wall time with one process × (s + (1 − s) / n)
```

The share `s` is fitted to the four measurements on the fast cores, which have identical cores like
a cluster node, and comes out as 0.027 for the HR grid. A larger grid gives each process more cells
relative to the cells it exchanges with its neighbours, so `s` is divided by the square root of the
ratio of cells. The cost of a run scales with the number of cells and inversely with the average
time step.

The measurements were taken on the fast laptop cores, which reach 5.1 GHz. Cores of clusters and
cloud platforms usually sustain about 3 to 3.5 GHz with all cores loaded, at a similar amount of
work per clock cycle, and are therefore slower by a 0.6 to 0.7 factor. The production run
gives a second reference. With the fitted share `s` twelve fast laptop cores would need about 7.4
milliseconds per step, while the production run measured 8.6 milliseconds per step on twelve cores
of its machine, whose cores therefore ran at about 0.86 of the fast laptop cores. All estimates
below use `CORE_SPEED = 0.7` so every core is assumed to be 30 percent slower than a fast laptop
core. Wall hours and core hours are therefore 1.43 times higher than at laptop speed, while the
process counts do not change.

| Run | Grid | Cells | Time step | Work |
|---|---|---:|---:|---:|
| Polar Quarter Plane (2.5D), LR | 90 × 45 | 0.375 | 1.47 | 0.26 |
| Polar Quarter Plane (2.5D), HR | 120 × 90 | 1 | 1 | 1 |
| Half Polar Range (2.5D) | 120 × 180 | 2 | 1 | 2 |
| Full Equatorial Plane (2D) | 120 × 300 | 3.33 | 1.20 | 2.78 |
| Coarse Wedge (3D) | 120 × 180 × 60 | 120 | 0.15 | 800 |

Cells, time step and work are given relative to the HR run. The time step of LR is the ratio of the
average time steps of both production runs. The half polar range has the same cell sizes as the reference.
The equatorial plane has azimuthal cells slightly wider than the polar cells of the reference, and no
savings from leaving out radiation are assumed. The coarse wedge has small azimuthal cells near a polar
cutout, and its numbers are an order of magnitude only.

For each run the script chooses the largest number of processes that still keeps an efficiency of
0.7 and prints the wall hours, the core hours and the price at 0.05 US dollars per core hour:

| Run | Processes | Wall hours | Core hours | US dollars |
|---|---:|---:|---:|---:|
| Polar Quarter Plane (2.5D), LR | 10 | 8.0 | 80 | 4 |
| Polar Quarter Plane (2.5D), HR | 17 | 18.8 | 320 | 16 |
| Half Polar Range (2.5D) | 23 | 27.6 | 634 | 32 |
| Full Equatorial Plane (2D) | 30 | 29.5 | 886 | 44 |
| Coarse Wedge (3D) | 177 | 1448 | 256227 | 12811 |

![Extrapolation to other runs](results/extrapolation.png)

The left panel shows the wall hours of the two dimensional runs against the number of processes.
The filled dots are the measurements on the fast cores, converted to the assumed core speed, and
the open circles mark the process counts of the table at 70 percent efficiency. The right panel
shows the core hours of all runs at these process counts on a logarithmic scale, together with wall
hours and price.

> *All two dimensional runs of the calibration plan stay below about 900 core hours each, so even
> several iterations with a resolution study need only a few thousand core hours. A three
> dimensional run is about three orders of magnitude more expensive and becomes realistic only with
> a dedicated allocation. The constants `CORE_SPEED` `PRICE` `EFFICIENCY_MIN` `T_PLAN` and
> the list `SCENARIOS` in `scaling.py` can be adjusted to a target system, for example
> `CORE_SPEED = 1.0` for cores as fast as the laptop cores.*

### 7. Clean Up

`make clean` removes the object files. The binary, the restart copies and any new outputs are
ignored by `.gitignore` and only the setup files, the scripts, this file and the directory `results/`
belong in the repository.
