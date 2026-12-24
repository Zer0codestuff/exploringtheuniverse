#!/bin/sh
# waits for `bright` and `near 1`, then builds and fetches the single and hot star controls
cd "$(dirname "$0")/../.."; D=data/dynamics/third
until grep -q '^done' $D/bright.out; do sleep 10; done
.venv/bin/python programs/dynamics/thirdtarg.py 2 > $D/targ2.out 2>&1 || exit 1
until grep -q '^done' $D/near1.out; do sleep 10; done
exec .venv/bin/python programs/dynamics/thirdbulk.py near 2 $D/cones2.parquet > $D/near2.out 2>&1
