#!/usr/bin/env bash
# when_free.sh MEM LOG cmd... : waits until at most 2 of our python jobs run (set slots to 2 first), then runs the command capped
cd "$(git rev-parse --show-toplevel)"; m=$1; l=$2; shift 2
while [ "$(pgrep -fc '^\.venv/bin/python .*solarsystem/src/(runbin|joint|repair|census|masses|encspec|forced)\.py')" -gt 2 ]; do sleep 5; done
MEM=$m exec bin/capped "$@" >> "$l" 2>&1
