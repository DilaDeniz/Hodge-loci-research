# The length of a Hodge class — code and logs

All computations are exact modulo p = 16777213 (python-flint nmod_mat) at random hypersurfaces.
Requirements: python3, python-flint, sympy.

| log | script | checks |
|---|---|---|
| 01_three_planes.log | code/three_planes.py m seed | Theorem 5: codim T_m, h(3) for general class, h(3)=c_lin for the third plane, span of plane functionals (m=3,4,5,6) |
| 02_quadric_rank2.log | code/quadric_rank2.py d m seed | Theorem 6: h(d) general vs quadric class, span (d=4,5, m=3) |
| 03_ci_identity_beta.log | code/ci_and_beta.py | Theorem 1 against Chern classes (3391 cases); Theorem 7(1) bound (481 cases) |
| 04_length_vs_disc.log | code/cycle_A.py kind d seed | Table 2: Gorenstein algebra of Veronese, P1xP1xP1, Segre P2xP3 |
| 05_discriminants_chern.log | code/chern_checks.py | discriminants of all cycles in Tables 1-2 |
| 06_lg36_count.log | code/lg_count.py | codim of the LG(3,6) family (Section 7) |
| 07_split_level4.log | code/test_R_splittings.py | Theorem 8(1): h_tau(d) vs codim of the split family, ten level-4 cases |
| 08_split_level2.log | code/test_R_level2.py | Theorem 8(2): the same in level two, six cases (excess) |
| 09_split_theorem_checks.log | code/check_split_theorem.py | closed form h_A(d) vs 07/08, level-2 bound, injectivity of H on C' at every induction step |
| 10_split_blind.log | code/blind_split.py | five predictions of Theorem 8 made before computing, then computed |

Example: `cd code && python3 three_planes.py 5 7` (about a minute); `python3 cycle_A.py veronese 9 3` (a few minutes); `python3 check_split_theorem.py` (seconds); `python3 blind_split.py` (a few minutes). Run all scripts from inside `code/`.

## Added 24 Nov 2026
| file | content |
|---|---|
| tex/degenerate.tex (PDF in ../notes) | Degenerate Hodge classes on hypersurfaces: Theorem A (line), Theorem B (support), Cor C, Props D–G, Conjecture P1, Example (tests of (G)) |
| code/lg_disc2.py | disc of LG(3,6) on cubic 12-folds by torus localisation: 470 |
| code/lg36_first_order.sing, kernel_B3.py | B = (1,14,70,156,151,70,14,1), catalecticant rank 150, 6 extra directions (Freudenthal model) |
| code/lg36_wedge_model.py (+ generated .sing) | wedge model; the 6 directions = components of z ⌟ (L^T Ω L) |
| code/lg36_second_order_*.sing, so_rho.py, so_parse.py | second-order obstruction via S_10 = I(Z)^2 + J; logs 12, 13 |
| code/test_G_bank.py, logs/11_G_bank.log | hypothesis (G) on combinations of planes: 12/12 |
| code/c3mult.py | Sym^k of the 14-dim Sp(6) module (no C^6 in Sym^3) |
Run Singular scripts with the Singular binary shipped with Sage; Python scripts need python-flint.
