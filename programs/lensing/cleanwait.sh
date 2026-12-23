#!/usr/bin/env bash
# Wait until the Gaia archive answers, then run the clean check of the node with the new events (one process).
cd "$(dirname "$0")/../.."; U="https://gea.esac.esa.int/tap-server/tap/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY=SELECT+TOP+1+source_id+FROM+gaiadr4.vari_microlensing"
until [ "$(curl -s -o /dev/null -w '%{http_code}' -m 60 "$U")" = 200 ]; do sleep 120; done
echo "$(date) TAP BACK" >> data/lensing/chain_o.out; bin/cleanverify position-led-microlensing-dr4 one > data/lensing/cleanwait.out 2>&1
echo "$(date) CLEAN CHECK DONE $(tail -1 data/lensing/cleanwait.out)" >> data/lensing/chain_o.out
