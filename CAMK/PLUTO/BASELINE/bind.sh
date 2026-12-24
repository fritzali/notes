#!/usr/bin/env bash
# Pins each MPI rank to one CPU: the list in CPU_LIST if set, otherwise CPU number = rank.
# Laptop of the scaling test: CPU_LIST="0 2 4 6 1 3 5 7 8 10 12 14 9 11 13 15"
read -ra CPUS <<< "${CPU_LIST:-}"
RANK=${OMPI_COMM_WORLD_RANK:-0}
CPU=${CPUS[$RANK]:-$RANK}
echo "rank $RANK -> cpu $CPU" >&2
exec taskset -c "$CPU" "$@"

