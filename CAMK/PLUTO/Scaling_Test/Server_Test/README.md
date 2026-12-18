## PLUTO Server Test

This directory runs the high resolution setup of `FINAL` with the passive tracer fixed for
nonrelativistic radiation. It serves two purposes: reference runs on server cores, which measure
the core speed and the parallel scaling of the fixed setup for the AWS budget, and a long run that
shows how much the physics changes when viscosity and opacities follow the advected tracer instead
of the DiskFraction classifier.

The reference runs restart from output `2600` at 40000 gravitational times and advance by 10
gravitational times, exactly as in the scaling test one directory up, so all timings can be
compared directly. The long run starts from t = 0 and runs to 40000 gravitational times.

### Contents

| File | Purpose |
|---|---|
| `init.c` `definitions.h` `modifications.h` | setup of `../`, with the changes listed below |
| `visc_nu.c` `userdef_output.c` `flag_shock.c` `rad_step.c` | same as above |
| `rhs.c` `update_stage.c` | patched copies of the PLUTO 4.4 patch 4 sources |
| `pluto.ini` | reference runs, `tstop` set to `40010.0` |
| `pluto_long.ini` | long run, copied from `../../FINAL/` |
| `makefile` | copied from `../`, `PLUTO_DIR` has to be set on each machine |
| `bind.sh` | pins each MPI process to the CPU given in `CPU_LIST`, or to CPU n for rank n |
| `run_scaling.sh` | copied from `../` |
| `scaling.py` | evaluates a results directory and computes the AWS budget, see below |
| `results_laptop/` | reference run on the laptop |
| `results_azure/` | reference run on an Azure virtual machine |
| `results_pepi_tmp/` | scaling series on the CAMK workstation `pepi`, local disk |
| `results_pepi_home/` | same series in the network home directory, disturbed |

### 1. Changes From FINAL

1. `rhs.c` and `update_stage.c` add the scalar update that PLUTO 4.4 skips when nonrelativistic
   radiation is on. Local files take precedence over `$PLUTO_DIR/Src`, so the PLUTO installation
   itself stays unchanged.
2. `definitions.h` sets `USE_CMA NO`, since CMA divides the tracer flux by the tracer itself and
   gives 0/0 with a single tracer.
3. `visc_nu.c` and the opacities in `init.c` use the tracer, limited to the range 0 to 1, in place
   of `DiskFraction()`. The threshold `F_OPAC_MIN` still applies.
4. `init.c` has a new function `SeedTracer()`. After a restart it sets the tracer once from
   `DiskFraction()`, because the tracer of the old runs is frozen. A fresh run keeps the tracer of
   `Init()`, which matches the initial disk of `DiskFraction()` exactly.
5. `bind.sh` pins rank n to CPU n unless `CPU_LIST` is set.

`DiskFraction()` is still evaluated for the output variable `diskfrac`, so tracer and classifier can
be compared.

> *A test in the sandbox ran 333 steps from t = 0 to t = 2 serially. The tracer moved into 372
> cells where it was zero, stayed within 0 to 1 up to rounding, and a restart at t = 2 seeded the
> tracer and continued without problems.*

### 2. Setup

The reference runs need the restart files of the high resolution run, which exist only locally.
From the repository root on the laptop, pack only the PLUTO sources and this directory, since the
documentation of PLUTO consists of thousands of small files:

```
RUN=CAMK/PLUTO/Simulation_Main/BH_VISC_RAD_HD_TRC_COMP_FIX
tar czf pluto_min.tgz -C CAMK/PLUTO PLUTO/Src PLUTO/Config
tar czf server.tgz --exclude='*.o' --exclude=pluto --exclude='*.dbl' --exclude='*.out' \
    --exclude=long --exclude='results*' -C CAMK/PLUTO/Scaling_Test Server_Test
```

Copy both archives and the restart files `data.2600.dbl`, `restart.out`, `dbl.out`, `diskfrac.out`
and `grid.out` of `$RUN` to the machine. On the machine, unpack, move the restart files into the
directory and build:

```
tar xzf pluto_min.tgz && tar xzf server.tgz
mv data.2600.dbl restart.out dbl.out diskfrac.out grid.out Server_Test/
cd Server_Test
sed -i "s|^PLUTO_DIR .*|PLUTO_DIR    = $HOME/PLUTO|" makefile
make clean && make -j4
```

> *Where PLUTO is already installed, the archive `pluto_min.tgz` is not needed, but the
> installation has to be 4.4 patch 4, since `rhs.c` and `update_stage.c` are copies of exactly
> this version.*

### 3. Machines

| Machine | Processor | Cores | Clock | Open MPI |
|---|---|---|---|---|
| Laptop | AMD Ryzen AI 7 350 (Zen 5) | 4 fast, 4 compact | 5.1 GHz | 5.0.11 |
| Azure `D2as_v6` | AMD EPYC 9V74 (Zen 4, Genoa) | 1 | cloud | 4.1.6 |
| `pepi` | AMD Ryzen 9 5950X (Zen 3) | 16 | 3.4 GHz, boost enabled | 4.1.6 |

The complete hardware information is recorded in the `hardware.txt` log of each results directory.

#### Azure

The reference run on Azure used an Azure for Students subscription. Its policy allows only five
regions, namely Spain Central, Switzerland North, Austria East, Belgium Central and Denmark East,
and its quotas offer no regular machine of a useful size and cannot be raised. A spot machine
`D2as_v6` in Spain Central was available, with two vCPUs on one physical core of the Genoa
generation, the same generation as the AWS `c7a` instances. It ran Ubuntu 24.04 with SSH key login
and cost 0.02 USD per hour.

> *Auto shutdown is not offered in these regions, and a machine shut down from inside keeps being
> billed. The resource group was deleted right after the run.*

#### pepi

The workstation `pepi` at CAMK is reached through the gatekeeper with `ssh -J
fritza@ssh.camk.edu.pl fritza@pepi`. The logical CPUs 0 to 15 are the 16 physical cores and 16 to
31 their second hardware threads, so the default of `bind.sh` places one process per core. CPUs 0
to 7 and 8 to 15 share one L3 cache each. The driver `acpi-cpufreq` reports 3400 MHz as maximum
clock, but `/sys/devices/system/cpu/cpufreq/boost` shows boost as enabled.

The home directory is mounted from the network file server `lsd3`, while `/tmp` lies on the local
disk of `pepi`.

### 4. Run

On the laptop and on Azure only one process was run, with two repetitions:

```
CPU_LIST="0" NPS="1" REPEAT=2 ./run_scaling.sh
```

On the laptop the firmware profile was set to performance, as in the scaling test. On `pepi` the
full series was run twice, once in the home directory and once in a copy on the local disk:

```
mkdir -p /tmp/fritza && cp -r ~/Server_Test /tmp/fritza/
cd /tmp/fritza/Server_Test
NPS="1 2 4 8 12 16" REPEAT=2 ./run_scaling.sh
```

After each series the directory `results/` was renamed to the names listed in the contents, and the
results were copied back to the laptop, for `pepi` through the gatekeeper:

```
scp -J fritza@ssh.camk.edu.pl -r fritza@pepi:/tmp/fritza/Server_Test/results results_pepi_tmp
```

### 5. Evaluation

The evaluation reads `timings.csv` of a results directory, by default `results_pepi_tmp/`:

```
python3 scaling.py
python3 scaling.py results_pepi_home
```

It prints the scaling table and the serial fraction, writes `scaling.png` into the results directory
and computes the AWS budget of the results, which it prints and plots into `budget.png`. The budget
plot shows the wall time of each kind of run against the number of processes, with the planned
number marked, and the cost of each item in the budget.

### 6. Results

The two repetitions agree within 0.3 percent on all machines, except for the disturbed runs
described below.

#### Core Speed

| Machine | Seconds with one process | Speed relative to the laptop |
|---|---:|---:|
| Laptop | 57.5 | 1.00 |
| `pepi` | 77.1 | 0.75 |
| Azure | 97.1 | 0.59 |

The Genoa core on Azure reaches 0.59 of the speed of the fast laptop core. The extrapolation in the
scaling test assumed 0.7 and the first AWS budget 0.6, so the conservative value was close to the
measurement. Cloud cores run at lower clocks than desktop processors, so the Azure value is the
right basis for AWS.

#### Fixed Tracer

The same run on the laptop took 113.1 seconds with `FINAL` in the scaling test and 57.5 seconds
here, about 2 times faster. Evaluating `DiskFraction()` for viscosity and opacities in every cell
took about half of the run time, so future runs with the advected tracer cost half as much.

#### Scaling

The series on the local disk of `pepi`:

|  np | seconds | speedup | efficiency | s/t_g | run h | core h |
|---:|---:|---:|---:|---:|---:|---:|
|   1 |  77.2 |  1.00 | 1.00 | 7.72 | 85.7 |  85.7 |
|   2 |  39.7 |  1.94 | 0.97 | 3.97 | 44.1 |  88.2 |
|   4 |  21.1 |  3.66 | 0.91 | 2.11 | 23.4 |  93.8 |
|   8 |  11.5 |  6.72 | 0.84 | 1.15 | 12.8 | 102.0 |
|  12 |   8.6 |  8.95 | 0.75 | 0.86 |  9.6 | 114.9 |
|  16 |   7.1 | 10.81 | 0.68 | 0.71 |  7.9 | 126.9 |

The columns are the same as in the scaling test, with run and core hours for 40000 gravitational
times. A fit of Amdahl's law gives a serial fraction of 0.030, close to the 0.027 of `FINAL`, so
the fix does not change the parallel behavior. The plot shows the measured points with this fit.
The AWS budget assumes twice this value.

![Speedup and parallel efficiency](results_pepi_tmp/scaling.png)

> *The first series in the home directory was slowed down by load on the shared machine and its
> network file server. The load average reached 11 while the processors were 98 percent idle,
> which points to processes waiting for input and output. Four processes took 183 seconds in one
> repetition and 22 seconds in the next. The repeated series in `results_pepi_home/` is still
> disturbed at two processes and about 10 percent slower at 12 and 16, with a serial fraction of
> 0.064. Short timings on a shared machine should therefore run on its local disk.*

#### AWS Budget

The budget takes the measured 97.1 seconds per 10 gravitational times on one Genoa core and assumes
cloud cores 15 percent slower than that. Its parallel scaling follows Amdahl's law with twice the
serial fraction fitted on `pepi`, which is 0.061 for the high resolution grid and decreases with the
square root of the number of cells for larger grids. It further assumes runs of 50000 gravitational
times, an outer radius of 300 gravitational radii, 40 percent for repeated or failed runs and 20
percent contingency, at on demand prices in EU (Ireland). Magnetic runs are assumed to cost 1.8
times as much per cell, with a 20 percent shorter time step and 1.5 times the resolution, over 15000
gravitational times.

| Item | Processes | Core Hours per Run | Runs | USD |
|---|---:|---:|---:|---:|
| Quarter plane, low resolution tests | 8 | 110 | 8 | 100 |
| Quarter plane, production | 16 | 480 | 16 | 600 |
| Both hemispheres | 32 | 1600 | 6 | 800 |
| Equatorial plane | 32 | 1400 | 8 | 900 |
| Resolution check | 48 | 5500 | 2 | 900 |
| Magnetic fields, both hemispheres | 64 | 4400 | 3 | 1000 |
| Three dimensional pilot | 192 | 15000 | 1 | 900 |
| Compute | | | | 5200 |
| Storage, data transfer and setup | | | | 1200 |
| Contingency, 20 percent | | | | 1300 |
| Total | | | | 7700 |

All numbers are computed in `scaling.py` and rounded to 100 USD. The application requests the
student maximum of 5000 USD. Spot instances and the order of the steps, with the magnetic runs and
the three dimensional pilot last, cover the difference.

![Wall time and cost of the AWS budget](results_pepi_tmp/budget.png)

### 7. Long Run

The long run starts from t = 0 with the settings of `FINAL` and runs on 16 processes on `pepi`,
inside a `screen` session in the home directory:

```
screen -S pluto
cd ~/Server_Test && mkdir -p long && cd long
cp ../pluto ../pluto_long.ini .
nice -n 10 mpirun -np 16 --bind-to none ../bind.sh ./pluto -i pluto_long.ini
```

The session is left with Ctrl+A and D and resumed with `screen -r pluto`. The progress can be
followed from any login with

```
tail -f ~/Server_Test/long/pluto.0.log
```

The outputs 50 to 250, which are 1000 gravitational times, took 12.5 minutes, or 0.75 seconds per
gravitational time, so the full run takes about 8.5 hours. The time step stays near 5.5 × 10⁻³, and
the maximum Mach number reaches values of about 58000 in the first few hundred gravitational times,
exactly as in the log of the original high resolution run. These come from cold and fast gas in the
corona and near the inner boundary, where the density floor applies.

> *The run writes about 11 GB, which fits into the home directory but not into the shared `/tmp`.*

The outputs are compared with the high resolution run: surface density, accretion rate, the wave
period of about 350 gravitational times, the inflow stream and the corona, and the tracer against
`diskfrac`.

### 8. Clean Up

On Azure, deleting the resource group of the machine removes the machine, its disk, its address and
its network. The group `NetworkWatcherRG` that Azure creates automatically is free and may stay. On
`pepi`, the copy in `/tmp/fritza` is removed after the results are copied home.
