#!/bin/bash
# version 1.8: the geometric input of Theorem P (planes inside a 3-plane, 3-planes inside a 4-plane)
cd "$(dirname "$0")"; R=../results
run () { name=$1; shift; echo "[$(date +%H:%M:%S)] $name: $*"; { time "$@" ; } > $R/$name.log 2>&1 || echo "   FAILED: $name"; }
run 109_cylinder_step python3 cylinder_step.py
