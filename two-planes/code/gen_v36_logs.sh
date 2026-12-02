#!/bin/bash
# version 3.6: scrolls in every degree, primitive families of degree d (Veronese, Legendrian varieties),
# joins of scrolls, isolated Hodge classes on Fermat fourfolds.  Needs python-flint, sympy and
# passagemath-singular (pip install passagemath-singular) for cyc_sing.py.  About 1.5 hours on two cores.
cd "$(dirname "$0")"; R=../results
run () { name=$1; shift; echo "[$(date +%H:%M:%S)] $name: $*"; { "$@" ; } > $R/$name.log 2>&1 || echo "   FAILED: $name"; }
# Theorem scrolld: direct cycle criterion (toric), prediction from C[V_n] with weights (1, d-2), and checks for d <= 8, m <= 9
run 189_scrolls_every_degree bash -c 'echo "-- direct cycle criterion"; for a in "4 3 S(1,2,2)" "4 4 S(1,1,2,2)" "5 3 S(1,2,2)" "6 2 S(2,2)" "7 2 S(2,2)" "6 3 S(1,2,2)"; do python3 cycle_criterion.py $a; done; echo "-- prediction"; for a in "3 5" "3 6" "4 3" "4 4" "5 3" "6 2" "7 2" "6 3" "4 5"; do python3 scroll_degree_d.py $a; done; echo "-- checks"; python3 scroll_degree_d_checks.py 8 9'
# Proposition primd: Veronese surface, P1 x Q^k, LG(3,6) (Singular); primitive squares
run 190_freudenthal bash -c 'for a in "Ver 6" "Ver 7" "Ver 8" "P1Q2 4" "P1Q2 5" "P1Q4 3" "P1Q3 4" "LG36 3" "Ver 9" "Ver 10" "P1Q2 6" "P1Q5 3" "Ver 11" "Ver 12"; do python3 freudenthal_cycles.py $a 2>&1 | grep -v "standard basis"; done; python3 cycle_squares_d.py'
# Proposition fermat
run 191_fermat_isolated bash -c 'for a in "4 3" "6 2" "8 2" "9 2" "10 2"; do python3 fermat_isolated.py $a; done'
# Proposition scrolljoin
run 193_scroll_joins bash -c 'for a in "4 4" "4 4 b" "5 3" "5 3 b"; do python3 scroll_joins.py $a 2>&1 | grep -v "standard basis"; done; python3 scroll_join_count.py'
run 194_cartan_acm python3 cartan_acm.py
# Grassmannian discrepancies: Hodge numbers by HRR (Gr(2,7) takes over 30 minutes in sympy) and the Bott-nonvanishing residual groups
run 195_hrr_gr bash -c 'for a in "5 1,2" "6 2,3" "6 1,3" "6 1,2" "6 1,1,1,2" "7 2,2"; do python3 hrr_gr.py $a; done'
run 196_bott_gr bash -c 'for a in "2 5 1 4" "2 6 1 4" "2 7 1 5"; do python3 bott_gr.py $a; done'
