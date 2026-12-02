"""Legendrian (Freudenthal) varieties and the Veronese surface as cycles on hypersurfaces (cycle criterion via
cyc_sing.py).  Z_J in P(C+J+J+C) = P^{2m+1}, m = dim J: P^1 x Q^k (m = k+1), LG(3,6) (m = 6), Gr(3,6) (m = 9);
the Veronese surface v_2(P^2) in P^5 (m = 2).  usage: python3 freudenthal_cycles.py case d"""
import sys; sys.path.insert(0, '.')
from cyc_sing import run, p1_times_quadric, freudenthal, veronese_surface
case, d = sys.argv[1], int(sys.argv[2])
if case.startswith("P1Q"):
    k = int(case[3:]); run(d, k + 1, p1_times_quadric(k), f"P1xQ{k}", full=True)
elif case == "LG36": run(d, 6, freudenthal('R'), "LG(3,6)", full=(len(sys.argv) > 3))
elif case == "Gr36": run(d, 9, freudenthal('C'), "Gr(3,6)", full=(len(sys.argv) > 3))
elif case == "Ver": run(d, 2, veronese_surface, "v2(P2)", full=True)
