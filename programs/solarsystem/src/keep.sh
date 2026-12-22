#!/usr/bin/env bash
# keep.sh LOG MEM cmd... : rerun a checkpointed job until it exits cleanly (jobs may be killed when the shared slice is full)
cd "$(git rev-parse --show-toplevel)"
log=$1; export MEM=$2; shift 2
for i in $(seq 40); do bin/capped "$@" >> $log 2>&1 && exit 0; echo "restart $i $(date +%H:%M)" >> $log; sleep 45; done
