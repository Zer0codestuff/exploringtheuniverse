#!/usr/bin/env bash
# waits for the parts of the MPC bulk file (NumObs.txt.gz fetched by byte ranges), then extracts the ground astrometry of our asteroids to obs.bin
cd "$(git rev-parse --show-toplevel)/data/solarsystem/mpcbulk"
while [ "$(stat -c %s part? | awk "{s+=\$1}END{printf \"%.0f\",s}")" -lt 9109431211 ]; do sleep 20; done
cat part0 part1 part2 part3 part4 part5 part6 | gzip -dc | ../../../programs/solarsystem/bin/obs80 ids.bin obs.tmp.bin && mv obs.tmp.bin obs.bin
