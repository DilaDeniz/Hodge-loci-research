#!/bin/bash
# version 1.4 logs: threefold lattice table, Enriques-Fano threefolds (about 15 min)
cd "$(dirname "$0")"; R=../results
run () { name=$1; shift; echo "[$(date +%H:%M:%S)] $name: $*"; { time "$@" ; } > $R/$name.log 2>&1 || echo "   FAILED: $name"; }
run 97_threefold_lattices python3 threefold_D.py
run 98_ef6_split python3 ef6_split.py 1
for s in 1 2; do run 99_ef7_class_s$s python3 ef_class.py EF7 $s; done
run 98_ef6_loci python3 ef.py EF6 1 5
