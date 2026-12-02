#!/bin/bash
# version 1.3 logs: Carlson–Griffiths tool, flag degeneration into split cubics, split points of V_Z (about 20 min)
cd "$(dirname "$0")"; R=../results
run () { name=$1; shift; echo "[$(date +%H:%M:%S)] $name: $*"; { time "$@" ; } > $R/$name.log 2>&1 || echo "   FAILED: $name"; }
run 90_cg_validate_planes python3 validate_cg.py 0
for k in 0 1 3; do run 91_cg_validate_flag_k$k python3 validate_flag.py $k 1; done
run 92_rank2_flag_section python3 rank2_test.py 1
for s in 1 2; do run 93_split_flag_s$s python3 split_flag.py $s; done
run 94_xstar_rank python3 xstar_rank.py 3
for s in 1 2; do run 95_xstar_pipeline_s$s python3 exact_independent_xstar.py 1000000007 $s xstar; done
run 96_toric_cells python3 toric_inspect.py
