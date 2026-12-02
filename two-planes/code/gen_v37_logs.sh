#!/bin/bash
# version 3.7: complete intersections in Gr(k,n) (Hodge numbers by Koszul and Borel-Weil-Bott, the level picture,
# residual Bott terms on Gr(3,n)) and the natural normalisation of lambda_* on Grassmannians (chains of
# codimension-one pairs, symmetries swapping the planes).  Needs python-flint and sympy.  About 20 minutes.
cd "$(dirname "$0")"; R=../results
run () { name=$1; shift; echo "[$(date +%H:%M:%S)] $name: $*"; { "$@" ; } > $R/$name.log 2>&1 || echo "   FAILED: $name"; }
# Proposition grklevel: validation against known Hodge numbers, then level <= 2 scans
run 197_grk_level bash -c 'echo "== log 197: Hodge numbers of complete intersections in Gr(k,n) by Koszul and Borel-Weil-Bott (code/hodge_ci_grk.py)"; echo "-- validation:"; for a in "2 5 1,2" "2 5 2,2" "2 6 1,1,1,2" "2 6 2,3" "2 7 2,2" "3 6 1,1,1,1,1" "3 10 1"; do python3 hodge_ci_grk.py $a; done; echo "-- level <= 2 scan, Gr(3,n), n = 6..11, degrees <= 4, sum d <= n+1:"; for n in 6 7 8 9 10 11; do python3 hodge_ci_grk.py scan 3 $n 4; done; echo "-- level <= 2 scan, Gr(2,n), n = 5..10 and Gr(4,8), Gr(4,9):"; for kn in "2 5" "2 6" "2 7" "2 8" "2 9" "2 10" "4 8" "4 9"; do python3 hodge_ci_grk.py scan $kn 4; done'
# residual terms from the failure of Bott vanishing on Gr(3,n)
run 198_bott_gr3 bash -c 'for n in 6 7 8; do echo "== Gr(3,$n)"; python3 bott_gr.py 3 $n 2 4; done'
# Proposition lamstar: chains of codimension-one pairs, and symmetries swapping the planes
run 199_lambda_star bash -c 'echo "== log 199: natural normalisation of lambda_* by chains of codimension-one pairs (code/lambda_star_nat.py)"; for c in sr-pt-22 sr-pt-13 rr-dj1-13; do python3 lambda_star_nat.py $c 1 2 3 4 5; done'
run 200_lambda_star_sym bash -c 'echo "# log 200: lambda_* in natural normalisation by a symmetry swapping the planes (lambda_star_sym.py), p = 1000003"; python3 lambda_star_sym.py 1 2 3 4 5'
