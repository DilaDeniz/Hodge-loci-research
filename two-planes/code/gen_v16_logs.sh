#!/bin/bash
# version 1.6: the localisation proof of Theorem E (n = 8) and the normality behind Proposition L (about 10 min)
cd "$(dirname "$0")"; R=../results
run () { name=$1; shift; echo "[$(date +%H:%M:%S)] $name: $*"; { time "$@" ; } > $R/$name.log 2>&1 || echo "   FAILED: $name"; }
run 103_binary_identities python3 binary_check.py
run 104_n8_local_steps python3 n8_local_check.py 1000003 1
for s in 1 2; do run 105_flag_normality_s$s python3 flag_normality.py $s; done
