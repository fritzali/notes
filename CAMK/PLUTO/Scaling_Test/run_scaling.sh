#!/usr/bin/env bash
set -euo pipefail

NPS="${NPS:-1 2 4}"
REPEAT="${REPEAT:-2}"
RESTART="${RESTART:-2600}"
MPIRUN_OPTS="${MPIRUN_OPTS:---bind-to none}"

mkdir -p results
{
    date
    uname -a
    lscpu 2>/dev/null || sysctl -n machdep.cpu.brand_string
    mpirun --version | head -n 1
} > results/hardware.txt

if [ "${APPEND:-0}" != "1" ]; then
    echo "np,repeat,seconds" > results/timings.csv
fi

for np in $NPS; do
    for k in $(seq 1 "$REPEAT"); do
        rm -f pluto.*.log
        start=$(python3 -c 'import time; print(time.time())')
        mpirun -np "$np" $MPIRUN_OPTS ./bind.sh ./pluto -restart "$RESTART" > "results/stdout_np${np}_${k}.txt" 2>&1
        end=$(python3 -c 'import time; print(time.time())')
        seconds=$(python3 -c "print(f'{$end - $start:.2f}')")
        echo "$np,$k,$seconds" >> results/timings.csv
        cp pluto.0.log "results/pluto_np${np}_${k}.log"
        echo "np = $np, repeat $k: $seconds s"
    done
done
