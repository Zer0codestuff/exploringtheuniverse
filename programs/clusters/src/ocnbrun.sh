#!/usr/bin/env bash
# all N-body runs of round 11 (tag c); $1 = part (0 or 1) of 2
i=0
for s in 0 1 2 3; do for n in Hyades Praesepe ComaBer NGC752 Alessi9 Ruprecht147 NGC6633 Alessi3 Collinder350 Alessi96 COINGaia13 Stock2; do for l in newton mond; do
  [ $l = mond ] && [ $s -ge 2 ] && continue
  i=$((i+1)); [ $((i%2)) -eq $1 ] && bin/capped .venv/bin/python programs/clusters/src/ocnb.py $n $l $s 0 0 c
done; done; done; echo DONE
