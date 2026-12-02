#!/bin/bash
# version 1.5: exact rational certificates (no primes in the logic) and the corrected smoothness test (S/J)_9 = 0
cd "$(dirname "$0")"; R=../results
run () { name=$1; shift; echo "[$(date +%H:%M:%S)] $name: $*"; { time "$@" ; } > $R/$name.log 2>&1 || echo "   FAILED: $name"; }
run 100_certify_generic_s4 python3 certify_exact.py 4 generic --smooth
run 101_certify_D_s2 python3 certify_exact.py 2 degM --smooth
for s in 1 7; do run 102_node_check_s$s python3 node_check.py $s; done
