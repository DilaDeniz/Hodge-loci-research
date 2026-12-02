#!/bin/bash
# version 2.6: rank of the pairing at the general point of H_lambda (arc of order 10), and Hassett cones at split points.
# Complete intersections (Proposition CI, Theorems CI_4, CI_6): about 10 minutes.
# Quartic fourfolds (Theorems A_4, C_4) and Hassett cones (Proposition O'): about 45 minutes; the arc: about 2.5 hours.  Needs python-flint.
cd "$(dirname "$0")"; R=../results
P1=16777213
run () { name=$1; shift; echo "[$(date +%H:%M:%S)] $name: $*"; { time "$@" ; } > $R/$name.log 2>&1 || echo "   FAILED: $name"; }
run 143_cones_plane      python3 run_cones.py plane 3
run 143_cones_dP5        python3 run_cones.py dP5 3
run 143_cones_dP6        python3 run_cones.py dP6 3
run 143_cones_enriques   python3 run_cones.py enriques 3
run 143_cones_S12        bash -c "python3 run_cones.py S12 3 5; python3 run_cones.py S12 3 6"
run 144_obstr_d_cubic     bash -c "python3 obstr_d.py 3 3 1; python3 obstr_d.py 3 3 11"
run 145_obstr_d_quartic   bash -c "python3 obstr_d.py 4 2 1; python3 obstr_d.py 4 2 2; python3 obstr_d.py 4 2 3"
run 146_quartic_kappa     python3 quartic_kappa.py
run 147_quartic_identity  python3 quartic_identity.py 20
run 148_quartic_det       python3 quartic_det.py
run 149_cubic_c2_sixfold  bash -c "python3 obstr_family.py 3 3 2 1; python3 obstr_family.py 3 3 2 5"
run 150_cubic_c2_eightfold bash -c "python3 obstr_family.py 3 4 2 1; python3 obstr_family.py 3 4 2 2"
run 151_quartic_o4        bash -c "python3 o4_quartic.py 31 2 1; python3 o4_quartic.py 32 2; python3 o4_quartic.py 32 3; python3 o4_quartic.py 33 1/2; python3 o4_quartic.py 33 -2; python3 o4_quartic.py 34 5"
run 152_theta_check       python3 theta_check.py
run 153_c2_block_check    python3 c2_block_check.py
run 154_quartic_block_check python3 quartic_block_check.py
run 155_block_codim       python3 block_codim.py
run 156_block_arc         bash -c "python3 block_arc.py quartic 5; python3 block_arc.py cubic 4"
run 157_scan_excess       python3 scan_excess.py 3,2,1 3,2,2 3,2,3 3,3,1 3,3,2 3,3,3 3,3,4 4,1,1 4,1,2 4,2,1 4,2,2 4,2,3 4,3,2 4,3,3 5,1,1 5,1,2 5,2,1 5,2,2 5,2,3 6,1,1 6,1,2 6,2,1 6,2,2 6,2,3
run 159_block_tangent     python3 block_tangent.py 7 11
run 160_ci_check_r1       python3 ci_check_r1.py
run 161_ci_scan           python3 ci_planes.py 3:3:2 3:3:3 4:2:2 3:4:2 2,3:2:1 2,3:2:2 2,3:2:3 2,2,2:2:1 2,2,2:2:2 2,2,2:2:3 2,4:2:1 2,4:2:2 2,4:2:3 3,3:2:1 3,3:2:2 3,3:2:3 2,2,3:2:2 2,3:3:1 2,3:3:2 2,3:3:3 2,3:3:4 3:4:1 3:4:3 3:4:4 2,2,3:2:1 2,2,3:2:3
run 162_ci_obstr          bash -c "for a in '3 3 3 1' '3 3 2 1' '4 2 2 1' '2,3 2 1 1' '2,3 2 1 2' '2,3 2 2 1' '2,3 2 2 2' '2,3 2 3 1' '2,3 2 3 2' '2,4 2 1 1' '3,3 2 1 1' '2,2,3 2 1 1'; do python3 ci_obstr.py \$a; done"
run 163_ci_kappa          python3 ci_kappa.py
run 164_ci_sixfold        bash -c "python3 ci_sixfold.py 1; python3 ci_sixfold.py 2"
run 165_excess_formula    python3 excess_formula.py
run 166_ci_excess         python3 ci_excess.py
run 167_ci_list           python3 ci_list.py 5 6 3
run 168_ci_obstr_8folds   bash -c "CI_MAXCOK=8 python3 ci_obstr.py 2,3 4 4 1; CI_MAXCOK=8 python3 ci_obstr.py 2,3 4 5 1"
run 169_ci_excess_more    python3 ci_excess.py 2,4:3:1 2,4:3:2 2,4:3:3 3,3:3:1 3,3:3:2 3,3:3:3 2,2,3:3:1 2,2,3:3:2 2,2,3:3:3 2,2,2,2:2:1 2,2,2,2:2:2 2,2,2,2:2:3 2,2,2,3:2:1 2,2,2,3:2:2 2,2,2:3:1 2,3:4:1 2,3:4:2 2,3:4:3 2,3:5:5 2,3:5:6
run 170_dc_planes         python3 dc_planes.py
run 171_dc_second         python3 dc_second.py
run 172_kappa_order       bash -c "python3 kappa_order.py 3; python3 kappa_order.py 5"
run 173_rank_on_D         python3 rank_on_D.py
run 174_node_ci_check     python3 node_ci_check.py 1 2 3
run 175_s_disjoint_check  bash -c "python3 s_disjoint_check.py 3 1; python3 s_disjoint_check.py 3 2; python3 s_disjoint_check.py 4 1"
run 176_s_point_check     bash -c "python3 s_point_check.py 4 1; python3 s_point_check.py 4 2"
run 177_dc_plane_kappa    bash -c "for e in 5 6 7 8; do python3 dc_plane_kappa.py \$e 1 2; done"
run 178_gm_planes         python3 gm_planes.py
run 158_generic_hodge     python3 generic_hodge.py 3,3,3 3,3,2 4,2,2 3,4,2
run 142_arc6_lam2_R10     python3 arc6.py $P1 1 2 10
