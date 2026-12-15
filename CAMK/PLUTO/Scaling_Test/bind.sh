#!/usr/bin/env bash
CPUS=(0 2 4 6 1 3 5 7 8 10 12 14 9 11 13 15)
RANK=${OMPI_COMM_WORLD_RANK:-0}
CPU=${CPUS[$RANK]}
echo "rank $RANK -> cpu $CPU" >&2
exec taskset -c "$CPU" "$@"
