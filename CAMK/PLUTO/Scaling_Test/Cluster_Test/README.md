# Cluster Test

This directory, inside the scaling test, runs the HR setup of `FINAL` with the passive tracer fixed
for nonrelativistic radiation. It serves two purposes: a scaling test on a server machine, which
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
> cells where it was zero, stayed within 0 to 1 up to rounding, and the run took 18 s instead of
> 32 s for `FINAL`. A restart at t = 2 seeded the tracer and continued without problems.*

## Virtual Machine

Use a machine with 8 physical cores, such as `F8as_v6` on Azure, with Ubuntu 24.04, SSH key login
and a 64 GB disk. Install the tools:

```bash
sudo apt update
sudo apt install -y build-essential openmpi-bin libopenmpi-dev python3-numpy python3-matplotlib tmux
```

Copy PLUTO, this directory and the restart files of the HR run from the laptop:

```bash
scp -r CAMK/PLUTO/PLUTO CAMK/PLUTO/Scaling_Test/Cluster_Test vm:
scp $RUN/data.2600.dbl $RUN/restart.out $RUN/dbl.out $RUN/diskfrac.out $RUN/grid.out vm:Cluster_Test/
```

On the machine, point the makefile to PLUTO and build:

```bash
cd Cluster_Test
sed -i "s|^PLUTO_DIR .*|PLUTO_DIR    = $HOME/PLUTO|" makefile
make clean && make
```

Work inside `tmux`, so the runs continue when the connection drops.

## Scaling Test

The test restarts from output 2600 at t = 40000 and runs to t = 40010, as on the laptop:

```bash
NPS="1 2 4 8" REPEAT=2 ./run_scaling.sh
python3 scaling.py
```

This takes about 15 minutes. Copy `results/` back to the laptop. The time for one process divided
by the laptop value of 113.14 s gives the inverse of the core speed used in the extrapolation.

## Long Run

The long run starts from t = 0 with the settings of `FINAL` and runs to t = 40000:

```bash
mkdir -p long && cd long
cp ../pluto ../pluto_long.ini .
mpirun -np 8 --bind-to none ../bind.sh ./pluto -i pluto_long.ini
```

This takes about 26 to 30 hours on 8 cores. It can be stopped after about 10000 gravitational
times if the early evolution already shows clear differences. Compare the outputs with the HR run:
surface density, accretion rate, the wave period of about 350 gravitational times, the inflow
stream and the corona, and the tracer against `diskfrac`.

> *Stop and delete the machine after the runs, and download only the outputs you need.*
