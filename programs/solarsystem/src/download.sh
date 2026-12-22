#!/usr/bin/env bash
# Download DR4 SSO bulk tables with md5 check, resumable.
cd "$(git rev-parse --show-toplevel)/data/solarsystem"
B=https://cdn.gea.esac.esa.int/Gaia/gdr4/Solar_system
get(){ # $1 table dir, $2 local, $3 md5, $4 relpath
 f=$2/$(basename $4); if [ -f $f.ok ]; then return; fi
 for i in 1 2 3; do curl -sf -C - -o $f $B/$1/$4 || true; [ "$(md5sum $f|cut -d' ' -f1)" = "$3" ] && touch $f.ok && return; rm -f $f; done; echo FAIL $4; }
export -f get; export B
grep parquet src/_MD5SUM.txt | awk '{print $1,$2}' | xargs -P3 -n2 bash -c 'get SsoSource src $0 $1'
grep parquet obs/_MD5SUM.txt | awk '{print $1,$2}' | xargs -P3 -n2 bash -c 'get SsoObservation obs $0 $1'
echo done
