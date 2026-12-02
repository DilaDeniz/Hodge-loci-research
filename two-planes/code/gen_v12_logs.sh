#!/bin/bash
# generates the v1.2 logs (sections 8-9 of run_all.sh), sequentially
cd "$(dirname "$0")"; R=../results
run () { name=$1; shift; echo "[$(date +%H:%M:%S)] $name: $*"; { time "$@" ; } > $R/$name.log 2>&1 || echo "   FAILED: $name"; }
run 75_n8_identity_p1_s501 python3 exact_n8_identity.py 2147483647 501
run 80_d_analysis_s1        python3 d_analysis.py 1
run 81_lattice_dp           python3 lattice_dp.py
run 82_scroll_D             python3 scroll_D.py
for s in 0 1 2; do run 83_flag_locus_s$s python3 flag_locus.py $s; done
for z in flag scroll122 scroll113 v5 p1p1p1; do run 84_zlocus_$z python3 zlocus.py $z 1; done
for m in -1 0 1; do run 85_configuration_m$m python3 disjoint_planes.py $m 3; done
for s in 11 12; do run 86_rank_at_D_s$s python3 rank_at_D.py $s; done
for md in W scroll glue; do run 87_glue_locus_$md python3 glue_locus.py $md 1 4; done
for w in generic D Dcone; do run 88_degen_v5type_$w python3 degen_test.py v5type $w 1 4; done
