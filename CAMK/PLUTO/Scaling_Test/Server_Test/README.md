# Server Test

This directory, inside the scaling test, runs the HR setup of `FINAL` with the passive tracer fixed
for nonrelativistic radiation. It serves two purposes: a reference run on a server core, which
measures the core speed for the AWS budget, and a long run that shows how much the physics changes
when viscosity and opacities follow the advected tracer instead of the DiskFraction classifier.

## Changes From FINAL

1. `rhs.c` and `update_stage.c` are patched copies of the PLUTO 4.4 patch 4 sources. Local files
   take precedence over `$PLUTO_DIR/Src`, so the PLUTO installation itself stays unchanged. The
   patch adds the scalar update that is skipped when radiation is on.
2. `definitions.h` sets `USE_CMA NO`, since CMA divides the tracer flux by the tracer itself and
   gives 0/0 with a single tracer.
3. `visc_nu.c` and the opacities in `init.c` use the tracer, limited to the range 0 to 1, in place
   of `DiskFraction()`. The threshold `F_OPAC_MIN` still applies.
4. `init.c` has a new function `SeedTracer()`. After a restart it sets the tracer once from
   `DiskFraction()`, because the tracer of the old runs is frozen. A fresh run keeps the tracer of
   `Init()`, which matches the initial disk of `DiskFraction()` exactly.
5. `bind.sh` pins rank n to CPU n unless `CPU_LIST` is set.

`DiskFraction()` is still evaluated for the output variable `diskfrac`, so both can be compared.

> *A test in the sandbox ran 333 steps from t = 0 to t = 2 serially. The tracer moved into 372
> cells where it was zero, stayed within 0 to 1 up to rounding, and a restart at t = 2 seeded the
> tracer and continued without problems.*

## Virtual Machine

The reference run used an Azure for Students subscription. Its quotas allow no regular machine
with more than a few cores, and only five regions: Spain Central, Switzerland North, Austria East,
Belgium Central and Denmark East. A spot machine `D2as_v6` in Spain Central was available, with
two vCPUs on one physical core of an AMD EPYC 9V74 of the Genoa generation, the same generation as
the AWS `c7a` instances. It cost 0.02 USD per hour. The machine ran Ubuntu 24.04 with SSH key login.

> *Auto shutdown is not offered in these regions. Delete the resource group after the test, since
> a machine shut down from inside keeps being billed.*

On the machine, install the tools:

```bash
sudo apt update
sudo apt install -y build-essential openmpi-bin libopenmpi-dev python3-numpy python3-matplotlib tmux
```

Copy only the PLUTO sources and this directory, packed into archives, and the restart files of the
HR run. From the repository root on the laptop:

```bash
K=~/.ssh/pluto-test_key.pem; VM=azureuser@<IP>
RUN=CAMK/PLUTO/Simulation_Main/BH_VISC_RAD_HD_TRC_COMP_FIX
tar czf pluto_min.tgz -C CAMK/PLUTO PLUTO/Src PLUTO/Config
tar czf server.tgz -C CAMK/PLUTO/Scaling_Test Server_Test
scp -i $K pluto_min.tgz server.tgz $VM:
scp -i $K $RUN/data.2600.dbl $RUN/restart.out $RUN/dbl.out $RUN/diskfrac.out $RUN/grid.out $VM:
```

On the machine, unpack and build:

```bash
tar xzf pluto_min.tgz && tar xzf server.tgz
mv data.2600.dbl restart.out dbl.out diskfrac.out grid.out Server_Test/
cd Server_Test
sed -i "s|^PLUTO_DIR .*|PLUTO_DIR    = $HOME/PLUTO|" makefile
make clean && make -j2
```

Work inside `tmux`, so the runs continue when the connection drops.

## Reference Run

The test restarts from output 2600 at t = 40000 and runs to t = 40010, as in the scaling test. On
the machine:

```bash
CPU_LIST="0" NPS="1" REPEAT=2 ./run_scaling.sh
```

The same run on the laptop gives a comparison with identical code. Inside this directory, with the
firmware profile set to performance as in the scaling test:

```bash
RUN=../../Simulation_Main/BH_VISC_RAD_HD_TRC_COMP_FIX
cp $RUN/data.2600.dbl $RUN/restart.out $RUN/dbl.out $RUN/diskfrac.out $RUN/grid.out .
sed -i "s|^PLUTO_DIR .*|PLUTO_DIR    = $PLUTO_DIR|" makefile
make clean && make -j8
CPU_LIST="0" NPS="1" REPEAT=2 ./run_scaling.sh
mv results results_laptop
```

Copy the results of the machine back to the laptop:

```bash
scp -i $K -r $VM:Server_Test/results results_azure
```

## Results

Both runs use one process for 10 gravitational times. The two repetitions agree to within 0.2 %.

| Machine | Processor | Seconds |
|---|---|---:|
| Laptop | AMD Ryzen AI 7 350, fast core | 57.5 |
| Azure `D2as_v6` | AMD EPYC 9V74 (Genoa) | 97.1 |
| Laptop, `FINAL` from the scaling test | AMD Ryzen AI 7 350, fast core | 113.1 |

1. **Server core speed.** A Genoa core runs at 57.5 / 97.1 = 0.59 of the fast laptop core. The
   extrapolation in the scaling test assumed 0.7 and the first AWS budget 0.6, so the conservative
   value was close to the measurement.
2. **Speedup from the fixed tracer.** The same laptop run took 113.1 s with `FINAL` and 57.5 s here,
   about 2 times faster. Evaluating `DiskFraction()` for viscosity and opacities in every cell
   took about half of the run time. Future runs with the advected tracer cost half as much.

> *The scaling with the number of processes was not measured for the new code, since the
> machine has only one physical core. The AWS budget therefore assumes twice the serial fraction
> of the scaling test.*

## AWS Budget

The budget takes the measured 97.1 s per 10 gravitational times on one Genoa core, assumes cloud
cores 15 % slower than that, twice the serial fraction, runs of 50000 gravitational times, an outer
radius of 300 gravitational radii, 40 % for repeated or failed runs and 20 % contingency, at on
demand prices in EU (Ireland). Magnetic runs are assumed to cost 1.8 times as much per cell, with a
20 % shorter time step and 1.5 times the resolution, over 15000 gravitational times.

| Item | Processes | Core Hours per Run | Runs | USD |
|---|---:|---:|---:|---:|
| Quarter plane, low resolution tests | 8 | 110 | 8 | 100 |
| Quarter plane, production | 16 | 460 | 16 | 600 |
| Both hemispheres | 32 | 1500 | 6 | 700 |
| Equatorial plane | 32 | 1300 | 8 | 800 |
| Resolution check | 48 | 5200 | 2 | 800 |
| Magnetic fields, both hemispheres | 64 | 4100 | 3 | 900 |
| Three dimensional pilot | 192 | 14000 | 1 | 800 |
| Compute | | | | 4700 |
| Storage, data transfer and setup | | | | 1200 |
| Contingency, 20 % | | | | 1200 |
| Total | | | | 7100 |

The application requests the student maximum of 5000 USD. Spot instances and the order of the
steps, with the magnetic runs and the three dimensional pilot last, cover the difference.

## Long Run

The long run starts from t = 0 with the settings of `FINAL` and runs to t = 40000. It is meant for
the laptop, where it takes about half the time of the original HR run:

```bash
mkdir -p long && cd long
cp ../pluto ../pluto_long.ini .
CPU_LIST="0 2 4 6 1 3 5 7 8 10 12 14 9 11 13 15" mpirun -np 12 --bind-to none ../bind.sh ./pluto -i pluto_long.ini
```

It can be stopped after about 10000 gravitational times if the early evolution already shows clear
differences. Compare the outputs with the HR run: surface density, accretion rate, the wave period
of about 350 gravitational times, the inflow stream and the corona, and the tracer against
`diskfrac`.
