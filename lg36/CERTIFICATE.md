# LG(3,6) on a cubic 12-fold: exact certificate

Setting. V14 = primitive 3-vectors of (C^6, ω), Z = LG(3,6) ⊂ P^13 cut out by the 21 moment quadrics
μ_A(z) = ω_V(Az, z), A ∈ sp6. Explicit integer cubic f = Σ_A l_A(z) μ_A(z) (seed 1, 386 terms, coefficients in
`lg_f_seed1.sing`). B = S/(I(Z) + J_f), σ = 7, deg Z = 16.

## Computations

| # | statement | method | log |
|---|---|---|---|
| 1 | dim (I(Z)+J_f)_3 = 404, so B_3 = 156 | exact integer rank (fmpz_mat) | logs/01 |
| 2 | six cubics c_a = z ⌟ (Lᵀ Ω L) independent mod (I+J_f)_3 (rank 410) | exact integer rank | logs/01 |
| 3 | x_k c_a ∈ (I+J_f)_4 for all 84 products (rank stays 2229) | exact integer rank | logs/01 |
| 4 | HF(B) = 1,14,70,156,151,70,14,1,0 | Singular std mod 32003 and mod 1000003 | logs/02 |
| 5 | catalecticant B_3 × B_4 → B_7 has rank 150 | Singular normal forms + flint rank, both primes | logs/02 |
| 6 | X ∩ H smooth for H: z0 = 2z1 − z2 + z3 + 3z5 − 2z8 + z11 − z13 | Singular std mod 32003: dim 0, vdim 8192 = 2^13 (1899 s) | logs/03 |
| 7 | no singular point of X with z0 − (…) = 1 | Singular slimgb mod 32003: GB = {1} (821 s) | logs/04 |

## Deductions

- 6 + 7: X is smooth mod p, hence smooth over Q (a singular point over Q̄ reduces to one mod p).
- [Z]_prim ≠ 0 since 3 ∤ 16. So τ is defined, I_τ is Gorenstein with socle degree 7, and I(Z) + J_f ⊆ I_τ.
  Hence dim_Q B_7 ≥ 1. Semicontinuity (rank over Q ≥ rank mod p) and 4 give dim_Q B_7 ≤ 1 and B_8 = 0.
  So B_7 = 1 over Q and φ_τ spans (B_7)*.
- Lower bound: take φ_Q primitive integral. Its reduction is nonzero and kills (I+J_f)_7 mod p, which has
  codimension 1 by 4, so it is φ_p. The catalecticant of φ_Q reduces to that of φ_p, so
  h_τ(3) = rank_Q ≥ rank_p = 150 by 5.
- Upper bound: by 3, c_a · S_4 ⊆ (I+J_f)_7 ⊆ ker φ_τ, so c_a ∈ (I_τ)_3; by 1 and 2,
  h_τ(3) ≤ 156 − 6 = 150.
- **h_τ(3) = 150 exactly.** T_X NL(τ) = (I_τ)_3 has codimension 150, while T_X V_Z = (I(Z)+J_f)_3 has
  codimension 156 (by 1). The Hodge locus has 6 more first-order directions than the LG(3,6) locus.

## Next step

That these 6 directions integrate to a smooth codim-150 component on which τ stays algebraic needs
Hom(M, M(3)) ≤ 150 for the matrix factorization M of Z (Theorem R + Orlov). The earlier code for this
(Shamash resolution, evaluation on Z, 4-way symmetry splitting) is not in the package and has to be rebuilt.
