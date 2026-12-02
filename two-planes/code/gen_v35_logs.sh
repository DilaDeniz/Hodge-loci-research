#!/bin/bash
# version 3.5: complete intersections in Gr(2,n) through the abelian/non-abelian bridge (Section 11).
# Needs python-flint and numpy.  About three hours on two cores; the second order on Gr(2,7)∩(1,1,1,2) is the longest part.
cd "$(dirname "$0")"; R=../results
run () { name=$1; shift; echo "[$(date +%H:%M:%S)] $name: $*"; { time "$@" ; } > $R/$name.log 2>&1 || echo "   FAILED: $name"; }
# Proposition B(4): dim R_(q,b) against h^{2k-q,q}_van
run 179_gr_jacobian bash -c 'for a in "6 1,1,1,2 0 1 2" "5 2,2 0 1 2" "5 1,3 0 1 2" "7 1,1,1,2 0 1 2" "6 2,2 1 2" "6 1,3 1 2" "7 1,2 2 3" "5 1,5 0 1" "5 3,4 0 1" "7 1,1,2,2 1 2" "8 1,1,1,1,1,2 1 2" "7 2,2 2 3" "6 2,3 1 2" "5 1,2 0 1 2" "6 1,2 1 2 3" "6 1,1,1,1 0 1 2"; do python3 jacring_gr.py $a; done'
# the three-plane relation on (1,3)-type complete intersections
run 180_gr_third_plane bash -c "python3 third_plane.py 5 1,3; python3 third_plane.py 6 1,1,1,3"
# Theorem E_Gr and Corollary L_Gr: every orbit of two planes, formula against the rank of M1 + lambda M2
run 181_gr_excess_scan bash -c 'for a in "5 2,2 --jac" "5 2,3 --jac" "5 3,3 --jac" "5 2,4 --jac" "5 1,3 --jac" "5 1,4 --jac" "6 1,1,1,2 --jac" "6 1,1,2,2 --jac" "6 1,2,2,2 --jac" "6 2,2,2,2 --jac" "6 1,1,1,3 --jac" "6 2,2" "6 2,3" "6 1,3" "6 3,3" "7 2,2" "7 1,1,1,1,1,1 --jac" "7 1,1,1,2 --jac" "8 1,1,1,1,1,1 --jac" "6 1,4" "7 1,1,2,2" "7 1,1,1,3" "8 1,1,1,1,1,2" "7 1,3" "7 2,3" "7 1,2" "6 1,1,1,1" "8 2,2" "7 2,2,2,2" "6 2,4" "5 1,5" "5 3,4"; do python3 scan_gr.py $a; done'
# Theorem II_Gr: lambda-structure on (I(Pi1) ∩ I(Pi2))_(k-1,b), then the full cokernel with exact exceptional sets
run 182_gr_lambda_structure bash -c "python3 lamstruct_gr.py 5 2,2 ss-cv-c1 rr-pt sr-pt sr-line; python3 lamstruct_gr.py 5 1,3 ss-cv-c1 rr-pt rr-dj1 sr-line sr-pt; python3 lamstruct_gr.py 6 1,1,1,2 ss-cv-c1 rr-pt rr-dj1 rr-dj0 sr-line sr-pt sr-dj2 sr-dj1; python3 lamstruct_gr.py 7 1,1,1,2 ss-cv-c1"
run 183_gr_second_order bash -c "python3 exc_full.py 5 2,2 ss-cv-c1 rr-pt sr-line sr-pt; python3 exc_full.py 5 1,3 ss-cv-c1 rr-pt rr-dj1 sr-line sr-pt; python3 exc_full.py 6 1,1,1,2 ss-cv-c1 rr-pt rr-dj1 rr-dj0 sr-line sr-pt sr-dj2 sr-dj1; NCHECK=1 python3 exc_full.py 7 1,1,1,2 ss-cv-c1"
run 184_segre_tenfold bash -c "python3 segre10.py 1; python3 segre10.py 2"
run 185_tenfold_cycles bash -c "python3 toric_criterion.py; python3 toric_squares.py"
run 186_joins bash -c "python3 cycle_criterion.py 3 5 \"Seg(1,4)\" \"Seg(2,3)\"; python3 cycle_criterion.py 4 3 \"Seg(1,2)\" \"Seg(1,1,1)\"; python3 cycle_criterion.py 4 4 \"S(0,1,1,1)\"; python3 cycle_criterion.py 3 1 \"S(3)\"; python3 cycle_criterion.py 3 2 \"S(1,2)\" \"S(0,3)\""
run 187_scrolls bash -c "for m in 2 3 4 5 6; do python3 scroll_series.py \$m; done; python3 scroll_square.py; python3 pf_check_m2.py"
run 188_scroll_theorem bash -c "python3 vmain_hilbert.py"
