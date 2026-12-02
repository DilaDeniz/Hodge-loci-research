#!/bin/bash
# version 1.7: where the eightfold obstruction vanishes (Theorem G)  (about 25 min)
cd "$(dirname "$0")"; R=../results
run () { name=$1; shift; echo "[$(date +%H:%M:%S)] $name: $*"; { time "$@" ; } > $R/$name.log 2>&1 || echo "   FAILED: $name"; }
run 106_d8_binary python3 d8_binary.py
run 107_d8_structure python3 d8_structure.py
run 108_d8_pipeline_K python3 d8_pipeline.py 1000003 1 K
run 108_d8_pipeline_I python3 d8_pipeline.py 1000003 2 I
run 108_d8_pipeline_P python3 d8_pipeline.py 1000003 2 P
