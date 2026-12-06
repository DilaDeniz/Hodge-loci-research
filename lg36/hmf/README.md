# Tightness of LG(3,6) in degree 3

Computes dim Hom_{HMF^gr(f)}(M, M(3)) for the matrix factorization M of O_Z, Z = LG(3,6), on a smooth cubic 12-fold X = V(f) invariant under a group G_8 = (Z/2)^3 preserving Z (f in `chosen_f.sing`).

Result: dim Hom(M, M(3)) = 150 = dim (S/I_tau)_3, summed over the 8 characters of G_8 (26 + 28 + 6×16). So M is tight in degree 3, and by Theorem R the Hodge locus NL(tau) is smooth of codimension 150 at X and tau stays algebraic along it (computer-assisted).

Pipeline (run inside this folder; `mkdir -p p6_data lg_data` first):
1. `Singular -q p6_shamash.sing && python3 validate_p6.py` : validation on a linear P^6 in a cubic 12-fold, expected and obtained 35.
2. `Singular -q lg36_shamash.sing` : resolution of S/I(Z), G_8 action, Shamash homotopies s_1..s_4 (Reynolds-averaged), every identity checked; also the Hilbert function of S/(I+J_f) = 1,14,70,156,151,70,14,1 and the catalecticant rank 150 for this f.
3. `python3 run_lg36.py` : stable Hom by evaluation at points of Z with certified unisolvency, mod p = 536870909 (about 20 minutes).
4. `Singular -q check_smooth_lg36.sing` : X smooth mod 32003, hence over Q (the reduction to 12 variables uses that df/dz0 and df/dz13 force z0 = z13 = 0).

Mod p to Q: dim over F_p bounds dim over Q from above (semicontinuity at a prime of good reduction with the same Betti numbers), and dim over Q is at least 150 (injectivity of (S/I_tau)_3), so dim over Q = 150.

The engine was drafted by an AI agent (computing worker) and corrected and audited by a second AI agent.
