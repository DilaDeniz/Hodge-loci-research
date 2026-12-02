#!/bin/bash
# version 1.9: Theorem P (Lemma on planes of a 3-plane), obstructions of every order, Eckardt cones, arcs in H_lambda, Segre fourfold.
# About 1.5 hours on two cores (the two arc computations to order 8 take 16 minutes each; run with "quick" to use order 6).
cd "$(dirname "$0")"; R=../results; MODE=${1:-full}
P1=16777213; P2=1000003
run () { name=$1; shift; echo "[$(date +%H:%M:%S)] $name: $*"; { time "$@" ; } > $R/$name.log 2>&1 || echo "   FAILED: $name"; }
run 110_cylinder_planes        python3 cylinder_planes.py 1
run 111_locN_test_n6           python3 locN_test.py 6 $P1 1 5
run 112_locN_test_n8           python3 locN_test.py 8 $P1 1 4
run 113_o4_scan_point1         python3 o4_scan.py $P1 1 D -1 2 1/2 3 -2 -1/2 1/3 -3 5
run 114_o4_scan_point2         python3 o4_scan.py $P2 3 D -1 2 -2 4 2/3 -1/3 7
run 115_higher_order_lam2      python3 higher_order_D.py 8 $P1 1 2 D 4
run 116_higher_order_lam-1     python3 higher_order_D.py 8 $P1 2 -1 D 4
run 117_eckardt_check          bash -c "python3 eckardt_check.py $P1 1 2; python3 eckardt_check.py $P2 4 -1 D"
run 118_eckardt_component      python3 eckardt_component.py $P1 1 2
ORD=8; [ "$MODE" = quick ] && ORD=6
run 119_arc6_lam2              python3 arc6.py $P1 1 2 $ORD
run 120_arc6_lam-1             python3 arc6.py $P1 1 -1 $ORD
run 121_arc6_more              bash -c "for l in -2 3 1/2; do python3 arc6.py $P1 2 \$l 6; done; python3 arc6.py $P2 3 2 6; python3 arc6.py $P2 3 -1 6"
run 122_kernel_quadric         python3 kernel_quadric.py $P1 1 2 6
run 123_segre                  bash -c "python3 segre_locus.py 1; python3 segre_locus.py 2; python3 segre_second_order.py 1; python3 segre_second_order.py 2"
run 124_flag_B                 bash -c "python3 flag_B.py 1; python3 flag_B.py 2"
