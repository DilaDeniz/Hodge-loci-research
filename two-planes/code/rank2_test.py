"""W_s = rank-2 section of Segre P2xP2 (B = diag(1,1,0)): singular at s = E22, contains σ_a = row 2 and σ_b = column 2.
Π1 = <σ_a, u>.  Reference 3-plane P generic (disjoint from W_s and Π1).  X ⊃ W_s ∪ Π1 ∪ P.
Triangle ratio T = (W_p·Π1_p)(Π1_p·P_p)(P_p·W_p)/(W_p^2 Π1_p^2 P_p^2) = -(W·Π1 - 2)/512  ->  W·Π1 = 2 - 512 T."""
import sys, numpy as np, time
from cg import *
seed = int(sys.argv[1]) if len(sys.argv) > 1 else 0
rng = np.random.default_rng(seed); R = lambda: int(rng.integers(1, p))
Bm = [[1, 0, 0], [0, 1, 0], [0, 0, 0]]
gW, M, emb = segre_section(Bm)
E = lambda i, j: [[int(a == i and b == j) for b in range(3)] for a in range(3)]
sig_a = [emb(E(2, 0)), emb(E(2, 1)), emb(E(2, 2))]
u = [R() for _ in range(8)]
P1 = linear_space(sig_a + [u])
Pref = linear_space([[R() for _ in range(8)] for _ in range(4)])
t0 = time.time()
f, dsp = random_cubic_in([gW, P1, Pref], rng)
C = Cubic(f)
phW, ph1, phP = C.phi(gW), C.phi(P1), C.phi(Pref)
T, Rs = tri(C, [phW, ph1, phP])
Tq = ratrec(T, 1000)
print(f"seed {seed}: cubics ⊃ W_s ∪ Π1 ∪ P: {dsp}-dim; R(W,Π1) = {Rs['R_ab']}, R(Π1,P) = {Rs['R_bc']} (exp 1/256), R(P,W) = {Rs['R_ca']} (exp 1/16)")
print(f"   triangle T = {Tq}  ->  W_s·Π1 = {2 - 512 * Tq if Tq is not None else None}   ({time.time()-t0:.0f}s)")
