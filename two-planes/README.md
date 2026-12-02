# Hodge loci of hypersurfaces in every degree and dimension: two linear subspaces, blocks, joins and scrolls

Computer-assisted note and fully reproducible code. **Version 3.7.**

**Author:** Zeynep Dila Deniz (Independent researcher)

## The claim
Let `X ⊂ P^7` be a smooth cubic sixfold containing two 3-planes `Π1, Π2` that meet in one point `p`. Let `δ = [Π1] + λ[Π2]` with `λ ∈ Q*`.

- **Movasati's conjecture** (Conj. 19.1(2) of his 2021 book; Conj. 0.1 and 0.2 in *Leaf schemes and Hodge loci*, 2026) says the Hodge locus `NL(δ)` has codimension 7, one less than the locus `V_Z` of cubics containing such a pair of planes.
- **Kloosterman** (arXiv:2312.12363, Thm 1.3) proved that at a general point either the conjecture holds or `NL(δ)` is nonreduced. Which one occurs was open.

This archive computes the second-order obstruction of `NL(δ)` along `V_Z`. It finds

    II(λ) = −¼ · λ(λ − 1) · det M_p

Here `M_p` is the 3×3 matrix of the tangent cone, at `p`, of the hyperplane section spanned by the two planes. Normalisations are given in the note.

Consequences (computer-assisted):

1. **For λ ∉ {0, 1} and very general `X`, `NL(δ)` is nonreduced and `NL(δ)_red = V_Z`.** Movasati's conjecture therefore fails for n = 6.
2. **The same holds for cubic eightfolds** containing two 4-planes that meet in a line (n = 8).
3. **The obstruction vanishes exactly on the divisor `D = {det M_p = 0}` (Theorem D).** This divisor contains the Fermat-type ("split") points where all of Movasati's computer evidence was obtained. Through every general point of D passes a second component `H_λ` of `NL(δ)`. It is smooth of the expected codimension 8 = h^{4,2}, and on it δ is a Hodge class on cubics that contain neither plane.

4. **The formula `κ = −¼ det M_p` holds identically**, as an identity of rational functions on the space of cubics containing the planes. This is proved by randomized identity testing: 20/20 points with coefficients uniform in F_p, for two primes.
5. **For n = 8 the obstruction is explicit (Theorem E).** Its ingredients are binary invariants along the intersection line ℓ:
   - the pencil of tangent-cone matrices `M(t)`;
   - its determinant cubic `C`;
   - the Jacobian `J` of the tangent-hyperplane map `ℓ → P¹`.

   For example, `κ_{x_i x_{3+j}} = −(1/40)·disc(J)·⟨J, adj M(t)_{ji}⟩`. The formula is proved by an exact randomized identity test: 6 points with coefficients uniform in F_p, two primes, 6/6 equal.
6. **The second component and algebraicity (Section 3).**
   - Along D the point p becomes a D₄ singularity of the hyperplane section, and the defect stays 2.
   - No family of hyperplane sections near it can carry δ on `H_λ` (Proposition G).
   - The lattice dictionary is `disc⟨h³, rΠ1 + řΠ2⟩ = −2(8r² − 2rř + 8ř²)`.
   - Explicit threefolds (Proposition I, Corollary J):
     - `V5` gives Kloosterman's atypical codim-7 component for λ = 1.
     - The flag threefold (λ = −1) fills only a divisor of its typical codim-8 Hodge locus, even after gluing on cubic threefolds.
     - Quintic scrolls `S(1,2,2)` fill a typical codim-8 Hodge locus completely.

See `../notes/hodge-loci-two-linear-subspaces-v3.7.pdf` for the statements, proofs and normalisations.

**New in v3.7: other Grassmannians and the natural value of λ\*.**
- **Gr(k,n), k ≥ 3** (`hodge_ci_grk.py`, logs 197, 198): the abelian/non-abelian bridge holds for every k (`J = J_T ∩ S`, `R = R_T^{SL_k}`); Hodge numbers of complete intersections by Koszul and Borel–Weil–Bott; the level ≤ 2 list on Gr(3,n) (e.g. Gr(3,6) ∩ (1⁵), h^{3,1} = 5; Gr(3,10) ∩ (1), K3 type) and the residual Bott terms `H¹(Ω³(2)) = 35, 140, 420`, `H³(Ω⁶(2)) = 1, 7, 28` on Gr(3,6), Gr(3,7), Gr(3,8). On Gr(3,6) ∩ (1⁵) the planes form two families of dimension 11 and the plane loci have codimension 4, while V_Z has codimension 8 > h^{3,1} = 5.
- **λ\* in natural normalisation** (`lambda_star_nat.py`, `lambda_star_sym.py`, logs 199, 200): calibrate the plane functionals by chains of codimension-one pairs (λ_c = 1, the quadric class) or by an involution swapping the planes. The surviving exceptional value is a sign: λ\* = −1 for a σ- and a ρ-plane through a point (Gr(2,5) ∩ (2,2), (1,3)), λ\* = +1 for two disjoint ρ-planes (Gr(2,5) ∩ (1,3) and Gr(2,6) ∩ (1,1,1,2)); constant over five random X each, chains and symmetry agree.

**New in v3.6: primitive families in every degree.**
- **Theorem (scrolls in every degree).** Every hypersurface of degree `d` through `S_m = S(1^{m−2},2,2)` is `⟨Λ, r₁∧r₂⟩` with `Λ` alternating of forms of degree `e = d−2`. The Gorenstein algebra of `[S_m]` is `B/(Q, Q′, Pf Λ)`, the specialisation of `C[V_n]` with weights `deg M = 1`, `deg Ω = e`: the resolution of `C[V_n]` ends in bidegree `(2n−2, n−1)`, so the socle degree is `e(n−1) = σ`. For every `d` and `m` in level ≥ 4 except `(d,m) = (3,4)` the hypersurfaces through `S_m` form a smooth component, not a join, of codimension `h⁰(O_S(d)) − 3m² − 8m − 1` (quartic sixfolds through a quintic scroll: codimension 63, algebra `(1,8,26,50,63,50,26,8,1)`). `[S_m]²_prim = −((1−d)^{m+1}((m+2)d² − 2(m+1)d − 2) + 2)/d³ ≠ 0` and `dim A = (−1)^m d [S_m]²_prim` (`scroll_degree_d.py`, `scroll_degree_d_checks.py`, log 189).
- **More primitive families** (`cyc_sing.py`, a Singular-based cycle criterion; log 190): the Veronese surface on fourfolds of degree 6–12 (codimension `(d+1)(2d+1) − 27`), `P¹×P¹×P¹` on quintic sixfolds (162), `P¹×Q³` on quartic eightfolds (189), `P¹×Q⁴` on cubic tenfolds (75). These are Legendrian varieties of Freudenthal triple systems; `LG(3,6)` on cubic twelvefolds has `dim B_σ = 1` but a tangent space six dimensions bigger, like the scroll for `m = 4`.
- **Scroll joins** (log 193): the cone over `S_{m−1}` (the join with a point) is two dimensions short of a component; the component is carried by the balanced scroll `S(1^{m−1},2)` spanning a hyperplane, with the join algebra `A_{S_{m−1}} ⊗ A_pt` and the codimension of the join theorem (checked by parameter count for `d ≤ 8`, `m ≤ 9`).
- **Isolated classes** (`fermat_isolated.py`, log 191): on Fermat fourfolds of degree 6, 8, 9, 10 a general exceptional Hodge class is isolated, `(I_τ)_d = (J)_d`; the exceptional type `(1,1,3,4,4,5)` on the sextic follows the Dwork pencil. All are algebraic by Shioda (`d ≤ 20`).
- **Separated points**: at `f = g(x) + h(y)` a Hodge class splits by `μ_d`-characters into a Künneth part on `X_g × X_h` and twisted parts; joins capture the product classes, and primitive families such as the scrolls carry the rest of the induction.
- **Joins with Cartan blocks** (Theorem joinC): the second join theorem holds with Cartan blocks; the dimension count replaces flatness (refined Gysin pullback), and the Cartan cycles `{x : x^# ∈ Y} ∩ P^9` are ACM (degree 21 arithmetically Gorenstein, degree 27 of type 2; `cartan_acm.py`, log 194). Example: cubic 20-folds through the cone over `P²×P³` joined with a Cartan block, codimension 924.
- **Grassmannian discrepancies** (logs 195, 196): Hirzebruch–Riemann–Roch with `T_G = S^*⊗C^n − S^*⊗S` gives `h^{4,2} = 4282` for `(2,3) ⊂ Gr(2,6)` (and 1001 for `(1,3)`, 22 for GM fourfolds). The extra element of the Griffiths-type ring is the residual term `H²(Gr(2,6), Ω⁶(3)) ≅ C` (Snow's failure of Bott vanishing): the differences 5, 1, 7 on `Gr(2,5)`, `Gr(2,6)`, `Gr(2,7)` are the dimensions of `H¹(Ω³(2))`, `H²(Ω⁶(3))`, `H²(Ω⁷(4))` at a twist equal to a partial sum of the degrees (`hrr_gr.py`, `bott_gr.py`).
- **Conjecture B′**: Veronese surfaces for every `d ≥ 6`, `P¹×Q^k` for every `k ≥ 2`, `d ≥ 4`, and scroll joins through hyperplane scrolls in every degree.
- Code: `scroll_degree_d.py`, `scroll_degree_d_checks.py`, `cyc_sing.py`, `cartan_acm.py`, `hrr_gr.py`, `bott_gr.py`, `freudenthal_cycles.py`, `cycle_squares_d.py`, `scroll_joins.py`, `scroll_join_count.py`, `fermat_isolated.py`; logs 189–196 via `code/gen_v36_logs.sh` (needs `passagemath-singular`).

**New in v3.5: complete intersections in Gr(2,n) through the abelian/non-abelian bridge (§11).**
- **Proposition B (the bridge):** `J = J_T ∩ S`, so the Jacobian ring of `X ⊂ Gr(2,n)` is the `SL_2`-invariant part of the Jacobian ring of the toric complete intersection in `P^{n−1} × P^{n−1}`. Residue forms are the Weyl-anti-invariant ones, and the Hodge numbers come from `χ_y` on `P^{n−1} × P^{n−1}` (Martin's formula).
- **Planes through the bridge:** a σ-plane lifts to `P(V_1) × P(V_{k+2})`, a ρ-plane to `P(V_2) × P(V_3)`. Their rings are cut out by the vertex and span derivatives of `F`, and the plane functional sits in bidegree `(k, b)`.
- **Theorem E_Gr:** the excess formula of Theorem E_CI holds with Gorenstein duality of the plane rings in place of toric duality. It is checked against the rank of `M_1 + λM_2` in all 196 configurations of 31 types. For planes meeting in codimension one (σσ with a common vertex, σρ in a line), `λ_c = 1` is the quadric class.
- **Corollary L_Gr:** the borderline types are the index-one Fano fourfolds `(2,2)`, `(1,3) ⊂ Gr(2,5)` and `(1,1,1,2) ⊂ Gr(2,6)`, and the sixfold `(1,1,1,2) ⊂ Gr(2,7)`.
- **Theorem II_Gr:** the second-order obstruction comes from Griffiths reduction along the `gl_n` vector fields (Lemma: `ψ(lG) = φ(Σ (D_ab l)|_Π β_ab)`). On the full cokernel, with exact exceptional sets, it decides 14 of the 18 borderline configurations: `NL(δ)` is nonreduced with `NL(δ)_red = V_Z` outside at most one value of `λ`. That value is `λ = 1` for codimension-one pairs, and two ρ-planes through a point on `Gr(2,5)` have no exceptional value at all. For `Gr(2,7) ∩ (1,1,1,2)`, `II = λ(λ−1)W`.
- **Next step:** in four cases on `Gr(2,6) ∩ (1,1,1,2)` the obstruction vanishes on a cone (identically, on a quartic curve, on a conic, on four lines). These are the candidates for new components (Proposition N).
- **The level picture:** for a hypersurface of degree `d` and dimension `2m`, with `σ = (d−2)(m+1)`, the level is `2⌊σ/d⌋`. Level ≤ 2 (`σ < 2d`) gives exactly the borderline list of Corollary L, and there the Hodge conjecture holds (Corollary, level two). In level ≥ 4 the Hodge locus of positive period dimension is a finite union of families (Baldi–Klingler–Ullmo). A cycle criterion (Lemma) tests any candidate family in every degree and dimension. The cubic tenfolds containing a Segre fivefold `P² × P³` form a new component of codimension 80, with Gorenstein algebra `(1,12,48,80,48,12,1)`, which is not a block (`segre10.py`, log 184). The join theorems give one codimension formula for blocks, cycle pieces and all their joins, in every degree and dimension: the coefficient of `t^d` in the product of the Hilbert series of the pieces. The pieces are points (linear spaces), the Segre fivefolds `P²×P³`, `P¹×P⁴` (cubics), the Segre threefolds `P¹×P²`, `P¹×P¹×P¹` (quartics), and the blocks `g·h`, `det`, `Pf`. For every `m ≥ 5` the cubic 2m-folds containing a cone over `P²×P³` form a component of codimension `80 + 48(m−5) + 12·C(m−5,2) + C(m−5,3)`; on quartic eightfolds the cone over `P¹×P²` gives codimension 89 with algebra `(1,7,25,56,89,103,89,56,25,7,1)`, as predicted (`cycle_criterion.py`, log 186). Scrolls `S(1^{m−2},2,2)` (minimal degree, every dimension): every cubic through them is `⟨Λ, r₁∧r₂⟩`; two socle elements of degree 2 and, for m even, `Pf(Λ)` lie in the kernel of `B → A`. **Theorem (scrolls), every m:** the Gorenstein algebra of the scroll is `B/(Q, Q′, Pf Λ)`, a specialisation of the coordinate ring of `V_n = {rank M ≤ 1, Ω Mᵀ = 0}` (n = m + 2), which is Gorenstein: it is a Segre product of the Huneke–Ulrich ring with `C[v₁,v₂]`, normal, and the collapsing of a homogeneous bundle on `P^{n−1} × P¹` with `ω_Z` pulled back from `O(−1,−1)` (Kempf, Bott). So for every m ≠ 4 the cubics through the scroll form a smooth component, of codimension (2m³ − 11m + 3)/3 for m ≥ 5 (1, 8 for m = 2, 3); for m = 4 `Pf(Λ)` is a cubic and the family lies in the closure of the Cartan block family (E6: 27 = (2,6) ⊕ (1,15)). Primitive square ((−1)^m 2^{m+1}(3m+10) − 2)/27 ≠ 0 (`scroll_series.py`, `vmain_hilbert.py`, logs 187–188). Conjecture B: every maximal family in level ≥ 4 is a family of cycles.
- Code: `hodge_gr.py`, `jacring_gr.py`, `grci.py`, `twoplanes_gr.py`, `linkage_gr.py`, `scan_gr.py`, `third_plane.py`, `second_gr.py`, `second_full.py`, `lamstruct_gr.py`, `exc_full.py`; for cycles and joins `segre10.py`, `toric_criterion.py`, `toric_squares.py`, `cycle_criterion.py`, `scroll_series.py`, `scroll_square.py`, `pf_check_m2.py`, `vmain_hilbert.py`; logs 179–188 via `code/gen_v35_logs.sh`.

**New in v3.4: the first non-toric rung, Gushel–Mukai fourfolds (§10).**
- GM fourfolds are of K3 type (`h^{3,1} = 1`), so every two-plane case is typical. The Hodge locus of `δ = rP₁ + řP₂` is a Heegner divisor.
- **Proposition 18:**
  - σ-planes have data (0, 1, 3) and discriminant d = 10; ρ-planes have (1, 0, 4) and d = 12. These agree with Debarre–Iliev–Manivel.
  - Two ρ-planes never meet in a line.
  - The discriminant of δ is an explicit binary form for every configuration (Table 1).
  - Two σ-planes meet in a line exactly when the σ-quadric surface splits. Then `P₁ + P₂ = σ₂ − σ₁₁`, so λ = 1 is the class of a quadric, as for codimension-one intersections on hypersurfaces.
  - δ is algebraic everywhere (Conte–Murre).
- `gm_planes.py` (log 178) computes the normal bundles and the whole table exactly.

**New in v3.3: every non-hypersurface borderline case is decided.**
- **Theorem S (planes meeting in a point), k ≥ 4:** `II(λ) ≠ 0` for every λ ≠ 0. Two cokernel directions do it:
  - along `y1^(k−2) y2 x_r2`: `II = −ℓ_1^p det N/((k+1)s_1) · λ(λ − λ_c)`;
  - along `y1^(k−4) y2 (g_2 G²_r1 − g_1 G²_r2)`: `II(λ_c) = −(2(ℓ_1^p)² Γ̂ − det N·Σ)/((k+1)s_1)`.

  The second direction exists only from k = 4 on, which is why λ_c = 1 is exceptional for k = 3. Checked exactly at k = 4 (`s_point_check.py`, log 176). Conjecture S is now a theorem.
- **Theorem II_dp (double planes, every e ≥ 5):** along `x_a x_b x_p^(e−5)`, `II = H(p)/(2ε_1) · λ(λ − 1)`. This is the localisation of Theorem C at the common point. Checked exactly for e = 5–8 (`dc_plane_kappa.py`, log 177).

**New in v3.2: the (2,3) series with disjoint planes, every dimension.**
- **Lemma 17.** The localisation works for every k. The critical points are the base points of k+1 quadrics through the node, with the node removed. The same holds with any h_a in the denominator.
- **Theorem S (disjoint planes), k ≥ 3:** `II(λ) ≠ 0` for every λ ≠ 0. Two cokernel directions settle it:
  - along `y1^(k−2) y2 x_ρ`: `II = −det N/((k+1)s_1) · λ(λ − λ_c)`;
  - along `y1^(k−3) y2 G²_ρ`: `II(λ_c) = 2(Γ − ℓ^ρ det N)/((k+1)s_1)`, a nonzero multiple of `disc(f_1)/det N`.

  For k = 2 the second direction does not exist, and λ_c = 1 is exceptional (the birth of H_λ). Checked exactly for k = 3, 4 by `s_disjoint_check.py` (log 175). Conjecture S is left only for k-planes meeting in a point, k ≥ 5.

**New in v3.1: one theorem for all; the node is a chart.**
- **Theorem E_CI is proved** (former Conjecture E_CI). The hypersurface proof goes through in the Cox ring `C[Π, y]` of the projective bundle `P(E|Π)` of the Cayley trick. The ring of a plane is not Artinian for r ≥ 2, so two lemmas replace the classical tools:
  - **toric duality** (`R_(1,0) × R_(ρ−(1,0)) → C` is perfect; Koszul complex, Leray spectral sequence, Bott vanishing on `P^m`);
  - **the transformation law** `φ_1(det 𝐌 · P) = ε_1 φ_L(P|L)` (Cramer's rule plus the block-triangular cone element of Cattani–Cox–Dickenstein), with `ε_1/ε_2 = (−1)^c`.

  So hypersurfaces, complete intersections and double covers are **one theorem about hypersurfaces in toric varieties**. For the (2,3) series the excess is exactly 1 in every dimension. Conjecture S now asks only for `II ≠ 0` (k ≥ 5).
- **The node is the chart y₂ = 1.** For (2,3) fourfolds the Cayley ring at `y₂ = 1, y₁ = t` is the nodal cubic `t f₁ + f₂`, and `P(E|Π)` is the blow-up of the 3-plane `⟨node, Π⟩` at the node.
  - **Residues at the critical points (Lemma 13).** The plane functional is the residue at the 7 critical points; these are the 8 base points of three quadrics with the node removed.
  - **Proposition 14 (no computer).** The node's contribution comes back through Euler–Jacobi, with `c(p) = det N`. This gives `κ = −det N/(3 s_1) = det N/3`, rank 7 at every point of V_Z, and the cokernel `y₂x₆`.
  - **Theorem CI_H** is no longer computer-assisted.
  - `node_ci_check.py` (log 174) builds configurations whose critical points are rational and checks both localisations exactly, along with `s_1 = −1 = −s_2`.

**New in v3.0: the second component, by similarity; why (2,3) is the infinite series.**
- **Proposition N (birth of a second component).** If V ⊂ NL(δ) has codimension equal to the number of equations, the rank of dΦ is constant (one less) along V, and the scalar obstruction κ vanishes at X0 without vanishing identically, then a new component of the same dimension passes through X0; it is smooth there when dκ(X0) ≠ 0. This is the mechanism behind H_λ for cubic sixfolds.
- **Theorem CI_H.** On (2,3) fourfolds with disjoint planes, κ = det N / 3 (the analogue of κ = −det M_p / 4), the rank stays 7 on D = {det N = 0}, and for every λ ∉ {0, 1} a second component H_λ, smooth of codimension 8 = h^{3,1}, meets V_Z along D. δ is algebraic on it (Conte–Murre). Former Conjecture CI. (`rank_on_D.py`, `kappa_order.py`, logs 172–173.)
- **Proposition Q_CI (the quadric direction).** A pure monomial in the y-variables sits in the degree of P (k ≥ 3) only when Σ(d_i − 1) = 3, i.e. for (2,3) and (2,2,2); such monomials are never cut by the equations of the planes. For the (2,3) series the bound is exactly `C·y_1^{k−1}`: excess ≤ 1 in every dimension.

**New in v2.9: double covers; more evidence for complete intersections.**
- **Double covers (Section 9).** `X = V(w² + wH + g) ⊂ P(1^{2k+1}, e)`, split k-planes `V(x_W, w)`. The variable w is one more normal variable (group R, equation `H|L` on L), so **Theorem E_dc** holds with the same proof: excess = `ker(det M_L : Λ_L,e_c → Λ_L,2e)`, `Λ_L = C[L]/(Q|L, H|L)`, `e_c = 2e − c(2e−2)`; 15 cases agree (`dc_planes.py`, log 170).
- **Corollary L_dc.** Positive excess only for double planes (c = 1), double quartic fourfolds (typical), double sextic and octic fourfolds (c = 1), double quartic sixfolds (c = 1, 2). **Theorem II_dc:** every borderline case has `II = λ(λ − λ_c)·(κ ≠ 0 or Q without zeros)` (`dc_second.py`, log 171).
- Theorem E_CI now checked in 51 cases, including (2,2,2,2), (2,2,2,3) and (2,3) tenfolds (log 169).

**New in v2.8: beyond hypersurfaces, by similarity.**
- **Dual form of Theorem E.** excess = `dim (C[L]/(Q_ρ|L, det M_L))` in the degree of P (and without `det M_L` at `λ_c`).
- **Theorem E_CI.** In the Cayley ring `F = Σ x_a x_b 𝐋_ab + Σ x_ρ 𝐐_ρ` (`𝐋 = Σ y_i L^i`, `𝐐 = Σ y_i Q^i`) has the shape of a hypersurface; replacing `C[L]` by the Cox ring `C[L, y]` gives the excess for complete intersections. Verified in 51 cases (`ci_excess.py`, logs 166, 169); proved in general in v3.1.
- **Corollary L_CI (`ci_list.py`, log 167).** For d_i ≤ 5, r ≤ 3, dim ≤ 12: beyond dimension 8 the only borderline cases form one infinite series — `(2,3)` complete intersections with two k-planes meeting in a point or disjoint (excess 1, spanned by `y_1^{k−1}`, the quadric direction; the node of the associated cubic keeps it alive). `(2,2,2)` is always typical.
- **Theorem CI₈.** `(2,3)` eightfolds, 4-planes meeting in a point or disjoint: `II = λ(λα + β)`, α, β independent — no exceptional λ (log 168). Conjecture: the same for every k ≥ 4.

**New in v2.7: the complete list for two linear subspaces on hypersurfaces.**
- **Theorem E (excess formula, Section 7.4).** For two k-planes meeting in `L = P^(k−c)` on a degree-d hypersurface, `dim T NL(Π1+λΠ2) − dim T V_Z = dim ker(det M_L : Λ_L,e → Λ_L,d)` for `λ ≠ λ_c = (−1)^(c+1)`, and `dim Λ_L,e` at `λ_c`; here `Λ_L = C[L]/(Q_ρ|L)`, `M_L = (L_ab|L)`, `e = d − c(d−2)`. Proof: linkage `a : b = a + (det M)`, the transformation law, Gorenstein duality.
- **Corollary L.** With the strong Lefschetz property of monomial complete intersections the excess is `max(0, h(e) − h(d))`. It is positive only for surfaces, cubic fourfolds (typical), cubic sixfolds and eightfolds (c = 1, 2, 3), quartic fourfolds (c = 1, 2) and quintic fourfolds (c = 1) — all decided (Kloosterman for c = 1, Theorems A, A′, A₄, B/T). Cubic tenfolds and beyond, quartic and quintic sixfolds and beyond, and degree ≥ 6: `NL(δ) = V_Z`, smooth, for every `λ ∉ {0, λ_c}`. The second-order exceptional values are the `λ_c`.
- `excess_formula.py`: formula = kernel of `det M_L` = computed excess in 30 cases (d ≤ 7, k ≤ 5), at generic λ and at λ_c. Log 165.

**New in v2.6: quartic fourfolds, complete intersections, the rank on H_λ, Hassett cones.**
- **Theorem A₄ (quartic fourfolds).** Let `X ⊂ P^5` be a smooth quartic fourfold containing two planes meeting in a point (the case `d = 4`, `k = 2` left open by Kloosterman). For `λ ∉ {0, −1}` and very general `X`, `NL(δ)` is nonreduced with `NL(δ)_red = V_Z`; its codimension is 12, not the expected 11.
- **Theorem C₄.** The second-order obstruction is `II(λ) = λ(λ+1) κ`, with `κ_{x_i x_j} = −c·adj(M_p)_{ji}`, `κ_{x4 x5} = c'·det M_p`, other components 0. It vanishes exactly on `{M_p = 0}` (codimension 4 in `V_Z`), which contains the Fermat-type points. The same program gives `II ∝ λ(λ−1)` for cubic sixfolds (Theorem C). Scripts `twoplanes_d.py`, `obstr_d.py`, `quartic_kappa.py`, `quartic_identity.py` (20/20), `quartic_det.py`.
- **Theorem A′ (cubics, subspaces meeting in codimension two).** For cubic sixfolds with two 3-planes meeting in a line and cubic eightfolds with two 4-planes meeting in a plane (`k = 3, 4`, left open by Kloosterman's Thm 1.3), `T NL(δ)` exceeds `T V_Z` by two dimensions and `II(λ) = λ(λ+1) Q`, where `Q` is a quadratic map from `C²` with no nonzero zero (nonzero resultant at two points each). Lemma 13′ (the tangent-cone version of Lemma 13) gives: for `λ ∉ {0, −1}`, `NL(δ)` is nonreduced with `NL(δ)_red = V_Z`. Script `obstr_family.py`, logs 149, 150.
- **Theorem Q₄ (quartic fourfolds, higher orders).** On `{M_p = 0}` the third-order obstruction vanishes in the six directions `x5 x_i` and is removed in the four adjugate directions by moving `M_p`; the fourth-order obstruction in the direction `x4 x5` is nonzero (λ = 2, 3, 1/2, −2, 5; four points). So no second component passes through the general point of `{M_p = 0}`, as for cubic eightfolds (Theorem Q). The period functionals of every order come from the jet reduction in degree d; the Griffiths identity holds in all variables for L ≤ 3 (`theta_check.py`). Scripts `o3_quartic.py`, `o4_quartic.py`, logs 151, 152.
- **The exceptional value is a block class.** For `c = 2` the bilinear part of `f` is the determinant of a 3×3 matrix with a zero corner. For cubics every member of `V_Z` is a block sum of type `L^(k−1)D`; for quartics a constant in the corner gives `P_1 P_2²`. Along an arc of the block family leaving `V_Z`, `Π1 − Π2` stays a Hodge class to order 4–5 while every other λ fails at order 1, and the rank of dΦ at λ = −1 equals the codimension of the block family (6, 16, 11). **Theorem X′:** near a very general point of `V_Z`, `NL(Π1 − Π2)` is smooth and equals the closure of that block family — codimension 6 and 16 for cubics (below `codim V_Z − 1`), 11 for quartic fourfolds (Kloosterman's Cor. 6.2, now with the component identified). The proof uses that the generic primitive Hodge classes of `V_Z` are spanned by `Π1, Π2` (`generic_hodge.py`: the annihilator of `J_σ + S_{σ−d}·T V_Z` is 2-dimensional) and that the tangent `G` of that arc satisfies `φ1(PG) = φ2(PG) ≠ 0`, so the block class is a multiple of `π1 − π2` (`block_tangent.py`). Logs 153–159.
- **All borderline cases settled.** With Kloosterman's results, the table in §2 covers every borderline case of two linear subspaces on cubic and quartic hypersurfaces; the exceptional value is λ = 1 for `c = 3` and λ = −1 for `c = 2`.
- **Theorem T, Corollary U.** An arc of order 10 in `H_λ` (λ = 2) gives the elementary divisors (12, 6, 9, 1) at ε^(0,2,4,8): the pairing `R_2 × R_2` has rank 28, the Gorenstein algebra of δ on `H_λ` is (1, 8, 28, 8, 1) and the cycles lie on no quadric. Hence the Eckardt-cone component for cubic eightfolds has codimension exactly 36 and is smooth and reduced at its general point.
- **Proposition O′ (Hassett cones).** At a split point the cone over a Hassett surface `S ⊂ P^5` deforms to first order in codimension `16 − q − k` (`q` quadrics through `S`, `k` extension steps). Plane 4, quintic del Pezzo 7 (both fill their components), projected sextic del Pezzo 13, Enriques Fano model 12, Nuer's rational surface of discriminant 36 (`P²` blown up in 12 points, `|10L − 3ΣE_{1..8} − 2ΣE_{9..12}|`) 16. Scripts `cone_test.py`, `run_cones.py`.
- Excess scan (`scan_excess.py`, log 157): the tangent space of `NL(δ)` exceeds that of `V_Z` only for `d ∈ {3,4}` with `c ≥ 2` and for codimension-one intersections (`c = 1`, treated by Kloosterman); for `d = 5, 6` and `c ≥ 2` there is no excess.
- **Complete intersections (Section 8).** Cayley trick: `F = Σ y_i f_i`, `H^{2k−q,q}_prim ≅ R_(q,b)`. The period functional of a linear subspace is the toric residue on `P(E|Π)` with respect to `G_w = (∂F/∂x_w)|Π`, normalised by the Cattani–Cox–Dickenstein element `Δ_σ`; for one equation it reproduces the hypersurface functionals exactly (`ci_check_r1.py`). `ci_planes.py` computes the first-order table, `ci_obstr.py` the second-order obstruction (jet reduction with `∂F/∂x_w`); both reproduce the hypersurface theorems.
- **Theorem CI₄ ((2,3) fourfolds in P^6).** Two planes meeting in a line / a point / disjoint: `II = λ(λ−1)Q`, `λ(λ+1)Q`, `λ(λ−1)κ` (Q without nonzero zeros, κ vanishing on `{det N = 0}`, N the quadric's pairing of the two spans). Outside the exceptional value `NL(δ)` is nonreduced with `NL_red = V_Z`. Every Hodge class is algebraic (Conte–Murre). A nodal cubic sixfold `x7 f1 + f2` explains the match with cubic sixfolds. **Conjecture CI:** an `H_λ`-type component through `{det N = 0}`.
- **Theorem CI₆ ((2,3) sixfolds in P^8).** 3-planes meeting in a line: `λ(λ+1)Q`; in a point: `λ(λ−1)κ`; disjoint: `II = λ(λα + β)` with α, β independent, so no exceptional value at all — a borderline case with no cubic analogue (cubic eightfolds with 4-planes meeting in a point have no excess).
- First-order table (Proposition CI): `(2,4)` and `(3,3)` fourfolds have excess only for planes meeting in a line, like quintic fourfolds; `(2,2,2)` has `h^{3,1} = 3`, so `V_Z` sits in a typical locus. Logs 160–164.
- Logs 142–173, produced by `code/gen_v26_logs.sh` (about 55 minutes plus 2.5 hours for the arc). Needs `python-flint`.

**New in v2.5: every degree d (Section 7).** Blocks `g·h` (codim 2, socle d−2) and `d×d` determinants (codim 4, socle 2(d−2), Gulliksen–Negård) satisfy socle = (d−2)/2 · codim, so the block rule holds for hypersurfaces of every degree: sums with total codimension 2m+2 give Hodge locus components of codimension h_d, with `τ² = (−d)^{k−1} ∏ a_i(d−a_i)/d · (−d(d²−1)/12)^a`. Quartic sixfolds: nine components, codimensions 19 to 134; `det A + det B` (4×4) verified exactly: Hilbert function (1,8,36,88,134,88,36,8,1). Logs 139–141.

**New in v2.4: the dichotomy.** For λ ∈ {0, ±1} the components are block families with tensor-product Gorenstein algebras and join cycles; for λ ∉ {0, ±1} the components H_λ are smooth and reduced but their Gorenstein algebra (1, 8, h₂ ≥ 27, 8, 1) is indecomposable (a nontrivial tensor product has h₂ ≤ 18). In both cases δ is algebraic (Theorem P).

**New in v2.3: validation of the block rule.** (1) `validate_linear.py`: the squares `τ² = (−1)^m ∏d/3` recomputed for all 37 types `L^b D^a P^c` with m ≤ 7 from intersection numbers of linear spaces only; the join constant −3 recomputed the same way (Remark 8). (2) `validate_d3.py`: at a random cubic tenfold `det A + det B + det C`, exact computation in degree 6 (12376 monomials): the socle is one-dimensional and `(I(Z) + J)_6 = I_6`. Logs `137`, `138`.

**New in v2.2: sums of n determinants (Proposition 9).** `det A_1 + … + det A_n` in `P^{4n−1}` is a Hodge locus component of codimension `(4/3)n(n−1)(8n−13)` (0, 8, 88, 304 for n = 1..4), with class of square `−2·6^{n−1}`, cycle of degree `3^n` and `Z² = 3^{n−1}(3^n − 2^n)`. Each new determinant multiplies the Hilbert series by `1+4t+t²` and the square by 6. On sums in separate variables the class is an alternating sum of `2^n` linear spaces. Log `136`.

**New in v2.1: the block rule is a theorem in every dimension 2m, for all four blocks.**
- **Theorem W.** Take cubic norms of the kinds `l·q`, `det` (3×3), `Pf` (6×6) and the Cartan cubic, with singular loci of codimension 2, 4, 6, 10 and degree d = 2, 6, 14, 78. If the codimensions add up to the number 2m+2 of variables, the family of sums is a component of a Hodge locus of cubic 2m-folds. Its codimension is the coefficient of t³ in the product of the h-vectors, and its class τ satisfies `τ² = (−1)^m ∏d_i / 3`.
- **Proof.** Each family contains sums in separate variables, where the cycle is a join of a point, a twisted cubic, a quintic del Pezzo surface or a fourfold on a Cartan section. Lemma (joins): the primitive class of a join is nonzero (Duque Franco–Villaflor Loyola) and `⟨J(a1,a2), J(b1,b2)⟩ = −3⟨a1,b1⟩⟨a2,b2⟩`.
- **Lemma (Cartan sections).** For an eight-dimensional section X of the Cartan cubic, the two Schubert classes of codimension 4 of the Cayley plane pull back under the adjoint map to fourfolds of degrees 27 and 21 with Gram matrix [[3,27,21],[27,269,163],[21,163,173]]; the primitive class has square 26 = 78/3. So these cubics form a component of codimension 28. Script: `cartan_classes.py` (torus localisation, exact).
- **Corollary Z.** The number of block components for cubic 2m-folds is the number of partitions of m+1 into parts 1, 2, 3, 5; all are atypical for m ≥ 4. For tenfolds there are eight, of codimensions 20, 32, 38, 52, 56, 62, 74, 88 (the last is `det A + det B + det C`).
- The conjecture of v2.0 is now proved; `Z² = 103` for `det A + Pf Ω`.

**New in v2.0: the components for λ = −1 by explicit equations, and the block rule (Section 6).**
- **Theorem X (two determinants), n = 6.** `H_{−1}` is the closure of the family of cubics `det A + det B`, where A and B are 3×3 matrices of linear forms. The family has codimension 8 and its general member is smooth. On it δ = ±([T] − 5h³), where `T = {rank [A; B] ≤ 2}` is a scroll of degree 15 in lines over `P²`, with `T² = 63`. The Gorenstein ideal of δ is `I_2(A) + I_2(B)`, with Hilbert function (1, 8, 18, 8, 1) = (1 + 4t + t²)². The flag locus is the boundary: `tr(L·adj M) = lim (det(M + tL) − det M)/t`. This answers the question of natural cycles for λ = −1. Scripts: `dd6.py`, `dd6_flag.py`, `chern_T.py`.
- **Theorem X, n = 8.** The cubics `l·q + det A + det B` (a hyperplane section is a sum of two determinants) form a component of `NL(Π1 − Π2)` of codimension 26. It contains `D8°` and the Segre locus as divisors, and the cone locus over `H_{−1}`. So the conjecture of v1.9 is now a theorem. Hilbert function (1, 9, 26, 26, 9, 1); the hyperplane section has 36 nodes. Script: `dd8.py`.
- **Theorem X, every dimension.** For cubic 2m-folds the cubics `l_1 q_1 + … + l_{m−3} q_{m−3} + det A + det B` form a component of a Hodge locus with class `[T] = 5h^m ± (Π1 − Π2)` and `T² = 75 − 3(−2)^{m−1}` (63, 99, 27 for m = 3, 4, 5). Script: `chern_blocks.py`.
- **Theorem W (block sums).** Take a sum of cubic norms of the kinds `l·q`, `det` (3×3) and `Pf` (6×6 skew), such that the codimensions 2, 4, 6 of their singular loci add up to the number of variables. Then the general member is smooth, the sum of the ideals of the singular loci is Gorenstein with socle in the middle degree, and the family is a component of a Hodge locus whose codimension is the coefficient of t³ in (1 + t)^b (1 + 4t + t²)^a (1 + 6t + 6t² + t³)^c. The cycle is explicit. Script: `blocks_all.py`.
- **Proposition Y (the list).** Sixfolds: 3-planes (codim 4), `P¹×P²` (6), `l·q + Pf` = cubics containing `V5` = Kloosterman's component for λ = 1 (7), `det + det` = `H_{−1}` (8). Eightfolds: codimensions 10, 16, 19, 26, and two families that are not cones over sixfold families: sections of the Cartan cubic (28) and `det A + Pf Ω` (31, a new atypical component). In all known cases `Z² = (z² + (−1)^m d)/3`, where z and d are the products of the degrees (1, 3, 5) and (2, 6, 14) attached to the blocks. Scripts: `chern_pf.py`, `chern_det.py`, `blocks_dims.py`, `polar_check.py`.
- **Conjecture (block rule).** Every block family is a Hodge locus component with this self-intersection, and the eight-dimensional sections of the Cartan cubic form a component of codimension 28. (Proved in v2.1.)
- Logs `125–135`, produced by `code/gen_v20_logs.sh` (about 15 minutes). Needs `python-flint`.

**New in v1.9: the second components for eightfolds (Section 5), and a complete proof of Theorem P.**
- **Theorem P, complete.** Step 1 is now proved by hand for sixfolds: for a plane Λ in a 3-plane Π ⊂ X0, the Fano scheme of planes is smooth at Λ exactly when the four conics `Q_i|Λ` are independent (20 exceptional planes for general X0). Step 5 (arbitrary smooth cubic) is an elementary specialisation of the intersection pairing. Attributions corrected: Esnault–Levine–Viehweg for CH_1 of all cubics, Shimada for the cylinder map of the general cubic, Terasoma for eightfolds with smooth B(X). Script: `cylinder_planes.py`.
- **Obstructions of every order (Lemma 5).** The period functionals of every pole order reduce to divisions in the polynomial ring of the plane ("jet reduction"). This gives the Taylor coefficients of the period map to any order, exactly. Scripts: `locN.py`, `locN_test.py`.
- **Theorem Q (n = 8).** On `D8°` the third-order obstruction vanishes. For λ = ±2, ±3, ±1/2, ±1/3, 2/3, 4, 5, 7 the fourth-order obstruction is nonzero, so no second component passes through the general point of `D8°`. For λ = −1 the fourth-order obstruction vanishes as well. Scripts: `higher_order_D.py`, `o4_scan.py`.
- **Theorem R (Eckardt cones).** If a cubic eightfold X has an Eckardt point v (the tangent section is a cone over a cubic sixfold X′), the cone map identifies `H^6_prim(X′)` with the invariant part of `H^8_prim(X)`, the period functional of a cone class is `φ(x7·P) = c·φ′(P)`, and `rank dΦ(X) = rank dΦ(X′) + rank B`, where B is the pairing `R_2 × R_2 → C` of the class on X′. Proved by hand; confirmed by `eckardt_check.py`.
- **Corollaries S, U.** The Eckardt cubics over the sixfold component `H_λ` form a family of codimension 36 inside NL(δ), not contained in `V_Z`. For general λ the component containing it has codimension 35 or 36 (less than the typical 45). Scripts: `eckardt_component.py`, `arc6.py`.
- **Theorem T (arcs in H_λ).** Along an arc of `H_λ` through D the pairing B has elementary divisors ε⁰ ×12, ε² ×6, ε⁴ ×9 for general λ, so its rank is at least 27; the remaining kernel is one quadric `x7² + O(ε)`. Hence the cycles representing δ at the general point of `H_λ` lie on at most one quadric (Remark 7). For λ = −1 the divisors are ε⁰ ×12, ε² ×6 only, and at cubics containing a flag threefold the rank is exactly 18. Scripts: `kernel_quadric.py`, `flag_B.py`.
- **Proposition V (Segre fourfold).** Cubic eightfolds containing `P²×P²` form a locus of codimension 27 inside NL(Π1 − Π2); the tangent space of the Hodge locus has codimension 26 there and the second-order obstruction vanishes. Scripts: `segre_locus.py`, `segre_second_order.py`.
- **Conjecture (n = 8, λ = −1).** A component of codimension 26 containing `D8°` and the Segre locus as divisors. The conjecture of v1.7 is withdrawn: its count assumed a nonzero third-order obstruction. (Proved in v2.0, Theorem X.)

- Logs `110–124`, produced by `code/gen_v19_logs.sh` (about 1.5 hours; `quick` uses arcs of order 6). Needs only `numpy` and `sympy`.

**New in v1.8: δ_t is algebraic on every component (Section 4, Theorem P).**
- **Theorem P.** On a smooth cubic sixfold or eightfold, every rational Hodge class of middle degree is algebraic. In particular, Movasati's class δ_t is algebraic at every point of every component of its Hodge locus, for every λ and for both n = 6 and n = 8.
- **Proof idea.** Use the Fano variety F of planes (n = 6) or 3-planes (n = 8) and the cylinder map `H^n(X) → H^2(F)`.
  - The map is nonzero. To see this, degenerate to a cubic containing a 3-plane Π: a pencil of planes inside Π sweeps out Π, and Π·(Π − h³/3) = −16/3 ≠ 0. The fact that the Fano variety is smooth there is checked in `cylinder_step.py`.
  - Monodromy then makes the map injective.
  - Hodge–Riemann gives a correspondence acting as a nonzero scalar.
  - Lefschetz (1,1) on F finishes the proof.
  - A specialisation step removes any smoothness assumption on F.
- **Explicit form.** δ_t is a rational combination of threefolds swept out by one-parameter families of planes.
- **Context.** For sixfolds this also follows from CH_1 = Q (Esnault–Levine–Viehweg) and the Bloch–Srinivas decomposition. For eightfolds, Terasoma (1990) proved it when the variety of 3-planes is smooth; the specialisation step removes that hypothesis.
- **What remains open:** finding natural cycles (like the flag threefold for λ = −1) at the general point of each component.

**New in v1.7: where the eightfold obstruction vanishes (Section 2.3).**
- **Theorem E′.** For cubic eightfolds, the obstruction vanishes (up to a locus of codimension ≥ 8) exactly when two conditions hold:
  - the pencil `M(t) = L_ij|ℓ` has a common kernel and a common cokernel, so `M ≅ N ⊕ 0`;
  - `det N(t)` is apolar to `J`.

  This locus `D8°` is irreducible of codimension 7 in `V_Z`. Geometrically, a 3-space through `ℓ` meets X in three planes; this is the D4 configuration of the sixfold case, spread along the line. The obstruction vanishes on `D8°` to first order exactly (the rank of `dκ` is 7), and `rank dΦ = 19` there. Scripts: `d8_binary.py`, `d8_structure.py`, `d8_pipeline.py`.
- **Conjecture (n = 8).** The second components are of the typical codimension 45. Each meets `V_Z` in a divisor of itself lying in `D8°`, of codimension 26 in `V_Z`. The supporting count: 26 third-order conditions, 7 of them absorbed by moving along `V_Z`.
- **Proposition F(1)** (p is a D4 point on D) now has a proof by hand.

**New in v1.6: the remaining gaps.**
- **Theorem E (eightfolds) is proved.** The node-localisation argument extends from the point `p` to the intersection line `ℓ` (Lemma 2):
  - `E_1|Π1` is the determinant cubic `det(L_ij|Π1)`, scaled by `r = −8/disc(J)`.
  - Only the two points of `ℓ` where `Q8` (or `Q9`) vanishes contribute.
  - The binary identities that turn the root sums into the transvectant formula are checked symbolically (`binary_check.py`).
  - Every step is also checked exactly mod p (`n8_local_check.py`).
  - Theorem B (failure of Movasati's Conjecture 0.2) now follows from Theorem E, not from a computation at one point.
- **Proposition L (the flat limit of the flag threefold) is proved.** It follows from 2- and 3-normality of the projected flag threefold, which is an open condition certified at one point (`flag_normality.py`).
- **Theorem O's split link is proved.** The genus-6 Enriques–Fano threefold is symmetric determinantal, hence ACM (Józefiak), so its cone degeneration has no embedded points.
- **Certification section rewritten.** Every computational input to a theorem is now an open condition, i.e. a rank, a nonvanishing, smoothness, or a dimension that equals its lower bound. Each is certified by one exact computation at one point. Identity tests and reconstructed intersection numbers are kept as confirmations only.

**New in v1.5: a classical proof of the formula, and exact certificates.**
- **Theorem C now has a short proof by hand.** The period functionals of the two planes, and their second-order terms, localise at the 15 nodes of the hyperplane section `Y0` (Lemma 1, via the Euler–Jacobi theorem). Only the common node `p` contributes, and its weight is `det M_p`. So `κ = −¼ det M_p` holds identically, with no randomized testing. As a consequence Theorem A (failure of Movasati's conjecture for n = 6) no longer depends on any computation beyond Kloosterman's first-order result.
- **Exact rational certificates** (`certify_exact.py`, logs `100–101`). The whole pipeline runs in exact rational arithmetic at explicit integer cubics: κ = 17/2 = −¼ det M_p at one of them, κ = 0 at one on D. `node_check.py` (logs `102`) checks Lemma 1 and every step of the proof exactly over Q on cubics whose 15 nodes are rational.
- **Corrected smoothness test.** `dim (S/J)_8 = 1` does not certify smoothness: a cubic with one node has it too. `cg.py` now also checks `(S/J)_9 = 0`, computed cheaply from the socle functional. All logs `90–99` were regenerated with the new test, and every cubic passes.
- **The question for λ ∉ {0, ±1}** is now stated as what it is: a case of the Hodge conjecture, proved here on D, on the split loci, on L_W (λ = −1) and on L_{Z6} (λ = −2).

**New in v1.4: beyond λ = ±1 (Section 3.4).**
- **A ladder of Hassett surfaces.** Since `D_pt(r,ř) = 8r² − 2rř + 8ř²` is the cubic fourfold discriminant of two disjoint planes, each λ corresponds to a Hassett divisor `C_D`:
  - λ = 0, 1, −1 ↔ D = 8, 14, 18 ↔ plane, quintic del Pezzo, sextic del Pezzo;
  - λ = −2 ↔ D = 44 ↔ Fano models of Enriques surfaces (degree 10);
  - λ = 2 ↔ D = 36 ↔ Enriques surfaces of degree 12.
- **Theorem O.** Let `Z6 ⊂ P⁶` be the Enriques–Fano threefold of genus 6 (rank ≤ 2 symmetric 4×4 matrices ∩ P⁶). Then cubics containing `Z6` form a codim-13 locus `L_{Z6} ⊂ H₋₂`. So δ is algebraic on a codim-5 subvariety of `H₋₂` (`ef.py`, `ef6_split.py`).
- **Cone-compatibility principle.** A threefold gives λ-cycles through the split degeneration only if `Z² = d² − 2S²`. This holds automatically for secant-defective threefolds (the flag) and for ACM threefolds in a hyperplane (V5, Z6).
- **The genus-7 Enriques–Fano threefold is not a λ = 2 cycle.** Carlson–Griffiths gives `Z7² = 40`, so D = 12, not 36 (`ef_class.py`).
- **Correction:** in Proposition I, `P¹×P¹×P¹` has `Z² = −2` and D = 21 (v1.3 said 0 and 18).
- Logs `97–99`, produced by `code/gen_v14_logs.sh`.

**New in v1.3:**
- **Theorem M: the second component for λ = −1 is the flag component.** We show H₋₁ = N_W, the Hodge locus component of the flag threefold W = F(1,2;3).
  - So δ is algebraic on two divisors of H₋₁: cubics with two planes, and cubics with a flag threefold.
  - It is also algebraic on the Hassett-split locus.
- **Ingredients:**
  - Exact Carlson–Griffiths intersection numbers computed from period functionals (`cg.py`).
  - A flat degeneration of W into cones over projected sextic del Pezzo surfaces, contained in every C₁₈-split cubic (`split_flag.py`).
  - Local irreducibility of H_λ at every point of D, including the split points (`xstar_rank.py`, `exact_independent_xstar.py`).
- **Correction to v1.2:** the "gluing" statement is withdrawn. First-order tests are not decisive at points where the fibre dimension jumps.
- Logs `90–96`, produced by `code/gen_v13_logs.sh`. This needs `python-flint`.

**New in v1.2:**
- The n = 8 formula is now a theorem (Theorem E).
- The second component holds along all of D (Theorem D).
- Section 3 is new: geometry at D, the hyperplane-section obstruction, the lattice dictionary and explicit threefolds.
- Logs `75–89` are new, produced by `code/gen_v12_logs.sh`.

**New in v1.1:**
- Theorem C (`κ = −¼ det M_p`) is proved by randomized identity testing.
- Section 2.2 gives the explicit n = 8 obstruction.
- Logs `55–56` and `70–74` are new.

## Contents
| Path | What it is |
|---|---|
| `tex/NOTE.tex` | Source of the note; the PDF is `notes/hodge-loci-two-linear-subspaces-v3.7.pdf` at the top level. |
| `run_all.sh` | Reproduces every computation. `./run_all.sh quick` takes about 15 min; `./run_all.sh full` takes about 2 h on 2 cores. |
| `code/` | Python sources (numpy; sympy only for the node analysis). |
| `results/` | Logs produced by `./run_all.sh full` from exactly this code. |
| `CITATION.cff`, `.zenodo.json` | Citation and Zenodo metadata. |
| `LICENSE` | MIT licence for the code. The note is licensed CC BY 4.0. |

## Reproduce
```bash
pip install -r requirements.txt     # numpy, sympy
./run_all.sh quick                  # or: ./run_all.sh full
grep -h -E "EQUAL|DIFFERENT|nonzero obstruction" results/*.log
```

## What each step checks
| Log prefix | Script | Checks |
|---|---|---|
| `00–03` | `validate_locus.py`, `calibrate_ag.py`, `generic_point.py`, `root_cause.py` | First-order engines. They reproduce Movasati's Table 1 and Prop. 21, the residue normalisation constant (81) and Kloosterman's Thm 1.3, and show that the extra tangent direction is `A_λ = λE1 − E2`. |
| `10–12` | `nodes.py`, `min_support.py`, `defect_check.py` | Node analysis of the hyperplane section: 15 ordinary nodes, defect 2, Gram determinant 84, so `ker i_* = 0`. |
| `20–28` | `series_run.py`, `validate_series.py`, `main_II.py`, `kappa.py`, `direct_check.py` | **Method I** in floating point. Fermat periods at every pole order are Taylor-expanded along `X_ε = F + εg`. Includes a cross-check against an independent residue computation and the split-direction calibration. |
| `30–34` | `exact_kappa.py` | **Method I, exact mod p.** Shows `κ = κ₃ε³` exactly. κ vanishes for cone/split directions and when rank `M_p` = 2, and `κ₃ / det M_p` is a universal constant. |
| `40–45` | `exact_obstruction.py` | **Method I, exact mod p, for general n.** Covers n = 6 with 5 different plane pairs and n = 8. For λ = 1 and split directions the obstruction is ≡ 0; for other λ it is nonzero. |
| `50–54` | `independent_check.py`, `exact_independent.py` | **Method II** for n = 6, at random integer cubics, with no Fermat point and no series. Checks `κ = −det M_p / 4`; this is exact mod p at 19 smooth examples. |
| `55–56` | `exact_identity_test.py` | **Randomized identity test** of `κ = −¼ det M_p`. Coefficients are uniform in F_p, 10 points per prime: 20/20 equal. |
| `60–61` | `validate_n8.py`, `independent_check_n8.py` | **n = 8:** a residue cross-check of the series, and Method II at 3 random cubic eightfolds. |
| `70–74` | `n8_law.py`, `n8_fit.py`, `n8_fit2.py`, `n8_predict.py` | **n = 8 explicit formula.** Covers the canonical functional `⟨J,·⟩`, the 3×3 block law, the covariant fit (4 examples) and the exact out-of-sample prediction (6 examples, 78 components). |
| `75` | `exact_n8_identity.py` | **Theorem E.** Exact randomized identity test: 6 points uniform in F_p, two primes. |
| `80` | `d_analysis.py` | Structure at D: D₄ at p, 12 nodes, defect 2, independence of the conditions, and the position of `A_λ` relative to the V_Z stratum. |
| `81–82` | `lattice_dp.py`, `scroll_D.py` | Lattice dictionary, self-intersection formula, del Pezzo and scroll table. |
| `83–84` | `flag_locus.py`, `zlocus.py` | `h⁰(N_Z)`, `codim L_Z` and `codim T NL([Z])` for V5, the flag threefold, P¹×P¹×P¹ and the quintic scrolls. |
| `85–86` | `disjoint_planes.py`, `rank_at_D.py` | Configurations (disjoint, point or line give codim 8, 7 or 6), and `rank dΦ = 7` on D. |
| `87` | `glue_locus.py` | The flag threefold glued to a cubic threefold along a cubic scroll surface: Hom = 72, codim T L = 9. |
| `88–89` | `degen_test.py` | First-order loci of reducible unions on V_Z. These are inconclusive at points where the fibre dimension jumps. |
| `90–92` | `cg.py`, `validate_cg.py`, `validate_flag.py`, `rank2_test.py` | Carlson–Griffiths intersection numbers: R(Π1,Π2) = 1/64; W·P = k for k = 0, 1, 3; and W_s·Π = 4 for the rank-2 flag section. |
| `93` | `split_flag.py`, `hom.py` | Flat degeneration of W into a cone over a projected sextic del Pezzo, contained in every C₁₈-split cubic; NL tangent codim 7 at split points. |
| `94–95` | `xstar_rank.py`, `exact_independent_xstar.py` | At split points of V_Z (M_p = 0): rank dΦ = 7, the Theorem C pipeline is regular, κ = 0. |
| `96` | `toric_inspect.py` | Toric degenerations of P²×P² with a cubic cell: cubic + three P⁴'s. |

## Disclosure
The computations, the code and the drafting of the note were carried out with the assistance of an AI agent, under the direction of the author. All reported results come from the code in this archive.

## Key references
- R. Kloosterman, *On a conjecture on Hodge loci of linear combinations of linear subvarieties*, arXiv:2312.12363.
- R. Kloosterman, *Hodge loci associated with linear subspaces intersecting in codimension one*, arXiv:2401.10775.
- H. Movasati, *A course in Hodge theory: with emphasis on multiple integrals*, Ch. 19 (2021).
- H. Movasati, *Leaf schemes and Hodge loci* (2026), https://w3.impa.br/~hossein/myarticles/LeafScheme.pdf
- H. Movasati, R. Villaflor Loyola, *Periods of linear algebraic cycles*, arXiv:1705.00084.
