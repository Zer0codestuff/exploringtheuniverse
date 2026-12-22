#!/usr/bin/env bash
# After the ingest: KMT-only light curves, bulk Gaia photometry of the targets, channel O fits and nulls (public data only, then with EWS), then channels A and B once the scan is complete.
cd "$(dirname "$0")/../.."; P=.venv/bin/python; L=data/lensing/chain_o.out
while [ -e data/allsky/ingest.lock ]; do sleep 60; done
( MEM=2G bin/capped $P programs/lensing/kmt_get.py $(cat data/kmt/only.txt); MEM=3G bin/capped $P programs/allsky/phot.py data/ogle/need_phot.parquet 2 ) >> $L 2>&1
export PUB=1; MEM=4G bin/capped $P programs/lensing/oscan.py 2 --new >> $L 2>&1; MEM=4G bin/capped $P programs/lensing/oscan.py 2 --null --new >> $L 2>&1; unset PUB; echo "$(date) O PUB DONE" >> $L
while pgrep -f "programs/allsky/scan.py" > /dev/null; do sleep 60; done
MEM=6G bin/capped $P programs/lensing/chan_b.py run 5 >> data/lensing/chan_b.out 2>&1; echo "$(date) B DONE" >> $L
MEM=6G bin/capped $P programs/lensing/chan_a.py run 5 >> data/lensing/chan_a.out 2>&1; echo "$(date) A DONE" >> $L
MEM=4G bin/capped $P programs/lensing/oscan.py 5 --new >> $L 2>&1; MEM=4G bin/capped $P programs/lensing/oscan.py 5 --null --new >> $L 2>&1; echo "$(date) CHAIN O DONE" >> $L
