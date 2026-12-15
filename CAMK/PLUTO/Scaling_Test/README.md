## PLUTO Scaling Test

Measures how the run time of the high resolution radiation run (`BH_VISC_RAD_HD_TRC_COMP_FIX`, 120 × 90 cells) depends on the
number of MPI processes, to choose a sensible core count and to estimate compute costs for future runs.

The test restarts from output `2600` (`t = 40000 t_g`, steady state) and advances to `t = 40001.5 t_g`, about 300 steps. All
runs compute exactly the same steps, so the wall times compare directly.

### Contents

| File | Purpose |
|---|---|
| `init.c`, `definitions.h`, `modifications.h`, `visc_nu.c`, `userdef_output.c`, `flag_shock.c`, `rad_step.c` | Setup, copied from `../FINAL/` |
| `pluto.ini` | Copied from `../FINAL/`, with `tstop` changed to `40001.5` |
| `makefile` | Generated locally with `Linux.mpicc.defs` |
| `run_scaling.sh` | Runs the test for a list of process counts |
| `scaling.py` | Evaluates the timings and plots speedup and efficiency |
| `results/` | Timings, logs, hardware info and plot |

### 1. Setup

```bash
cd CAMK/PLUTO/Scaling_Test
cp ../FINAL/{init.c,definitions.h,modifications.h,visc_nu.c,userdef_output.c,flag_shock.c,rad_step.c,pluto.ini} .
sed -i 's/^tstop .*/tstop             40001.5/' pluto.ini
grep tstop pluto.ini
```

Generate the makefile for this machine and compile:

```bash
python $PLUTO_DIR/setup.py      # keep the settings from definitions.h, choose Linux.mpicc.defs, then quit
make -j 4
```

### 2. Restart Data

The restart needs the final output of the HR run, which only exists locally:

```bash
RUN=../Simulation_Main/BH_VISC_RAD_HD_TRC_COMP_FIX
cp $RUN/data.2600.dbl $RUN/restart.out $RUN/dbl.out $RUN/diskfrac.out $RUN/grid.out .
```

`diskfrac.out` restores the DiskFraction state, so the classifier continues exactly as in the run.

### 3. Run

Find the number of physical cores and close other programs. Plug the laptop in and keep it on a hard surface, otherwise thermal
throttling distorts the timings.

```bash
lscpu | grep -E 'Model name|Socket\(s\)|Core\(s\) per socket|Thread\(s\) per core'
```

Then run with process counts up to the number of physical cores, for example on an 8 core machine:

```bash
chmod +x run_scaling.sh
NPS="1 2 4 6 8" REPEAT=2 ./run_scaling.sh
```

Each process count runs `REPEAT` times, and the evaluation uses the fastest of them. For more than the physical cores, add
`--oversubscribe` to `MPIRUN_OPTS`, e.g. `MPIRUN_OPTS="--bind-to core --oversubscribe"`. Hyperthreads rarely help PLUTO.

### 4. Evaluate

```bash
python scaling.py
```

This prints a table and writes `results/scaling.png`:

- `seconds`: wall time of the test, fastest repeat
- `speedup`: time with the fewest processes divided by the time with `np` processes (scaled to 1 if the list does not start at 1)
- `efficiency`: speedup per process, where 1 is ideal; below about 0.6 the extra cores are mostly wasted
- `s/t_g`: wall seconds per gravitational time
- `run h` and `core h`: wall hours and core hours for a full run of `40000 t_g` at this resolution

The core count to use is where the efficiency drops below about 0.6 to 0.7. The core hours of the full run at that count are the
number to quote in compute applications. For other grids, the cost scales roughly with the number of cells and inversely with the
time step, which is set by the smallest cell.

### 5. Clean Up

`make clean` removes the objects. The restart copies, the binary and any new outputs are ignored by `.gitignore`. Commit only the
sources, the scripts, this file and `results/`.
