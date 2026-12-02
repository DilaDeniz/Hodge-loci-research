#!/bin/bash
# version 2.0: sums of cubic norms (Section 6).  Two determinants (H_{-1} for sixfolds, the codimension-26 component for
# eightfolds), the block rule, and the Chern class computations.  About 15 minutes on two cores; needs python-flint.
cd "$(dirname "$0")"; R=../results
run () { name=$1; shift; echo "[$(date +%H:%M:%S)] $name: $*"; { time "$@" ; } > $R/$name.log 2>&1 || echo "   FAILED: $name"; }
run 125_dd6                    bash -c "python3 dd6.py 1; python3 dd6.py 2"
run 126_dd6_flag               bash -c "python3 dd6_flag.py 1; python3 dd6_flag.py 2"
run 127_dd8                    bash -c "python3 dd8.py 1; python3 dd8.py 3"
run 128_dd8_segre              bash -c "python3 dd8.py 2 segre; python3 dd8.py 4 segre"
run 129_blocks_sixfolds        bash -c "for b in LLLL LLD LP DD; do python3 blocks_all.py \$b 1; done"
run 130_blocks_eightfolds      bash -c "for b in LLLLL LLLD LLP LDD C DP; do python3 blocks_all.py \$b 1; done"
run 131_blocks_tenfolds        bash -c "python3 blocks_dims.py 2 2 1; python3 blocks_dims.py 3 0 1"
run 132_polar_cubics           python3 blocks_dims.py polar 1
run 133_chern                  bash -c "python3 chern_T.py; python3 chern_blocks.py; python3 chern_det.py; python3 chern_pf.py"
run 134_polar_check            python3 polar_check.py 1
run 135_cartan_classes         python3 cartan_classes.py
run 136_n_determinants         bash -c "for n in 1 2 3 4; do python3 blocks_dims.py \$n 0 1; done"
run 137_validate_linear        python3 validate_linear.py
run 138_validate_d3            python3 validate_d3.py 1
run 139_quartic_dd             python3 quartic_dd.py
run 140_atoms_d                python3 atoms_d.py
run 141_table_d                python3 table_d.py
