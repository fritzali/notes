## PLUTO Scaling Test

This directory measures how the run time of the high resolution radiation run depends on the number
of MPI processes. The results help to choose the number of processes for future runs and to estimate
the compute time needed on clusters or cloud platforms.

The test restarts the run from the steady state at 40000 gravitational times and advances it by 10
gravitational times, which takes about 1650 steps. Every run computes exactly the same steps, so the
wall times can be compared directly.

### Contents

| File | Purpose |
|---|---|
| `init.c` `definitions.h` `modifications.h` | setup, copied from `FINAL` |
| `visc_nu.c` `userdef_output.c` `flag_shock.c` | viscosity, output variables and shock flags |
| `rad_step.c` | changed PLUTO file for the implicit radiation step |
| `pluto.ini` `makefile` | run settings with a later end time, and build |
| `bind.sh` | pins each MPI process to one CPU |
| `run_scaling.sh` | runs the test for a list of process counts and records the wall times |
| `scaling.py` | evaluates the timings and extrapolates them to other runs |
| `results/` | timings, logs, hardware information and plots |
| `Server_Test/` | same test with the fixed tracer on other machines, with a cloud budget |

### Setup

The setup is the one of [`FINAL`](../FINAL) without changes, on its grid of 120 by 90 cells. The
restart needs these files of the `BH_VISC_RAD_HD_TRC_COMP_FIX` run, which exist only locally:

```
data.2600.dbl  restart.out  dbl.out  diskfrac.out  grid.out
```

With them in this directory, the code is compiled as usual:

<pre>
make PLUTO_DIR=<i>path</i>
</pre>

### Hardware

The test ran on a laptop with an AMD Ryzen AI 7 350 processor, which has two kinds of cores:

| Kind | Maximum Clock (GHz) | Physical Cores | Logical CPUs |
|---|---:|---:|---|
| fast (Zen 5) | 5.1 | 4 | `0 2 4 6` and `8 10 12 14` |
| compact (Zen 5c) | 3.5 | 4 | `1 3 5 7` and `9 11 13 15` |

The second group of each kind are the second hardware threads of the same cores. Fast and compact
cores alternate, so the default placement would use a compact core for the second process already.
The script `bind.sh` therefore fills the fast cores first, then the compact ones and then the second
threads. On another machine, the list in this script has to be adapted.

> *The laptop was plugged in, set to its performance profile and used for nothing else. The full
> hardware information is in the `results/hardware.txt` file.*

### Run

The first series uses one process per physical core, the second one adds the second hardware threads
and appends to the same file:

```
NPS="1 2 3 4 5 6 7 8" REPEAT=2 ./run_scaling.sh
APPEND=1 NPS="12 16" REPEAT=2 MPIRUN_OPTS="--bind-to none --oversubscribe" ./run_scaling.sh
python scaling.py
```

Both series together took about 15 minutes. The last command prints all tables and draws the plots.

### Results

The faster of two repetitions counts. They agree within 1 percent for every process count. The hours
are for a run of 40000 gravitational times:

| Processes | Seconds | Speedup | Efficiency | Wall Hours | Core Hours |
|---:|---:|---:|---:|---:|---:|
| 1 | 113.1 | 1.00 | 1.00 | 125.7 | 125.7 |
| 2 | 58.1 | 1.95 | 0.97 | 64.5 | 129.0 |
| 3 | 39.6 | 2.86 | 0.95 | 44.0 | 132.0 |
| 4 | 30.7 | 3.69 | 0.92 | 34.1 | 136.3 |
| 5 | 34.4 | 3.29 | 0.66 | 38.2 | 191.1 |
| 6 | 29.0 | 3.90 | 0.65 | 32.2 | 193.3 |
| 7 | 25.3 | 4.46 | 0.64 | 28.2 | 197.1 |
| 8 | 22.6 | 5.02 | 0.63 | 25.1 | 200.4 |
| 12 | 17.2 | 6.59 | 0.55 | 19.1 | 228.8 |
| 16 | 18.6 | 6.07 | 0.38 | 20.7 | 331.4 |

![Speedup and parallel efficiency](results/scaling.png)

- **Fast Cores:** up to four processes the run scales almost ideally.
- **Compact Cores:** with five processes the run is slower than with four. The grid is divided into
  equal parts and every step waits for the slowest one, which now runs on a compact core. This is a
  property of the processor and not of PLUTO.
- **Hardware Threads:** twelve processes are the fastest, since the second threads use capacity left
  idle on the cores. With sixteen they compete for the cores and the run becomes slower again.

On this laptop, four processes are the most efficient choice and twelve give the shortest wall time.

### Extrapolation

The script also estimates the cost of other runs on a cluster, for 50000 gravitational times each.
It fits the Amdahl law to the four measurements on the fast cores, which gives a share of about 3
percent of each step that does not get faster with more processes. For larger grids this share is
divided by the square root of the number of cells relative to the measured grid. The cores are
assumed to reach 0.7 of the speed of the fast laptop cores.

For each run, the script takes the largest number of processes with an efficiency of at least 0.7
and a price of 0.05 USD per core hour:

| Run | Grid | Processes | Wall Hours | Core Hours | Cost (USD) |
|---|---|---:|---:|---:|---:|
| quarter plane, low resolution | 90 by 45 | 10 | 8.0 | 80 | 4 |
| quarter plane, high resolution | 120 by 90 | 17 | 18.8 | 320 | 16 |
| both hemispheres | 120 by 180 | 23 | 27.6 | 634 | 32 |
| equatorial plane | 120 by 300 | 30 | 29.5 | 886 | 44 |
| coarse three dimensional wedge | 120 by 180 by 60 | 177 | 1448 | 256227 | 12811 |

![Extrapolation to other runs](results/extrapolation.png)

Two dimensional runs are cheap, while a three dimensional one costs several hundred times as much
and needs its own allocation. Its numbers are only an order of magnitude.

> *These estimates are superseded by the [`Server_Test`](Server_Test) results. Cloud cores turned
> out slower than assumed here, but the setup with the fixed tracer runs about twice as fast, so the
> same run costs about 40 percent less.*
