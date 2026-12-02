"""Second-order functional psi_Pi(H) for arbitrary H (not necessarily vanishing on the plane), and II(lambda) on the
full cokernel of dPhi_lambda (exact mod p).

1-jets along Pi: an element H of S is recorded mod I(Pi)^2 as (H_0 = H|_Pi, {l: H_l}) with l the Pluecker coordinates
off Pi.  Since Lambda_(k+1,b) = 0, H_0 = sum_ab beta_ab (D_ab F)|_Pi; with beta~_ab the Pluecker lift of beta_ab
(products of plane coordinates), H' = H - sum beta~_ab D_ab F lies in I(Pi), and Griffiths' reduction gives
    psi(H) = phi( sum_ab (D_ab beta~_ab)|_Pi ) + sum_l psi(l * H'_l),   H'_l = H_l - sum_ab beta_ab (D_ab F)_l .
For H in I(Pi) this is the formula of second_gr.py."""
import sys, itertools
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from grci import *
from second_gr import PlanePsi, Second, vec_to_poly
from twoplanes_gr import restrict_pmono
from linkage_gr import solve


class Jet:
    """1-jets along a plane: (h0: poly on (P,z), hl: {l: poly})"""
    def __init__(self, P, r):
        self.P, self.r = P, r

    def of_monomial(self, alpha, Tm, c=1):
        imgs = [self.P.restrict_pair(i, j) for (i, j) in Tm]
        bad = [t for t, x in enumerate(imgs) if x is None]
        if len(bad) > 1: return {}, {}
        e = [0] * self.P.nv; s = 1
        for t, x in enumerate(imgs):
            if x is None: continue
            e[x[0]] += 1; s *= x[1]
        mm = tuple(e) + tuple(alpha)
        if not bad: return {mm: c * s % PR}, {}
        return {}, {Tm[bad[0]]: {mm: c * s % PR}}

    def of_poly(self, poly):
        h0, hl = {}, {}
        for (alpha, Tm), c in poly.items():
            a0, al = self.of_monomial(alpha, Tm, c)
            h0 = padd(h0, a0)
            for l, q in al.items(): hl[l] = padd(hl.get(l, {}), q)
        return h0, hl

    @staticmethod
    def mul(J1, J2):
        a0, al = J1; b0, bl = J2
        c0 = pmul(a0, b0); cl = {}
        for l, q in al.items(): cl[l] = padd(cl.get(l, {}), pmul(q, b0))
        for l, q in bl.items(): cl[l] = padd(cl.get(l, {}), pmul(a0, q))
        return c0, cl


class PlanePsiFull(PlanePsi):
    def __init__(self, T, pi):
        super().__init__(T, pi)
        self.jet = Jet(self.P, self.r)
        self._DFjet = {}
        # Pluecker coordinate of each plane variable, with sign: v_t = s * p
        self.var_pair = {}
        for pq, (t, s) in self.P.rmap.items(): self.var_pair[t] = (pq, s)

    def DF_jet(self, a, b):
        """1-jet of D_ab F = sum_i z_i D_ab f_i along the plane"""
        key = (a, b)
        if key in self._DFjet: return self._DFjet[key]
        h0, hl = {}, {}
        for i, f in enumerate(self.X.fs):
            alpha = tuple(1 if t == i else 0 for t in range(self.r))
            for Tm, c in f.items():
                for t in range(len(Tm)):
                    for s2, (i2, j2) in D_pair(a, b, Tm[t][0], Tm[t][1]):
                        if i2 == j2: continue
                        pq, sg = ((i2, j2), 1) if i2 < j2 else ((j2, i2), -1)
                        mono = tuple(sorted(Tm[:t] + (pq,) + Tm[t + 1:]))
                        a0, al = self.jet.of_monomial(alpha, mono, c * s2 * sg)
                        h0 = padd(h0, a0)
                        for l, q in al.items(): hl[l] = padd(hl.get(l, {}), q)
        self._DFjet[key] = (h0, hl)
        return self._DFjet[key]

    def divide(self, G):
        """G (poly on (P,z), bidegree (k+1, b)) = sum beta_ab (D_ab F)|_P: list of ((a,b), beta poly)"""
        q, j = self.k + 1, self.b
        A, tgt, tix, cols, ker = self.division_setup(q, j)
        rhs = [0] * len(tgt)
        for m, v in G.items(): rhs[tix[m]] = v
        sol = solve(A, rhs)
        assert sol is not None, "H|_P not in the plane ideal"
        out = {}
        for c, (kind, gi, m) in enumerate(cols):
            if not sol[c]: continue
            if kind == 'D':
                ab = self.Dgens[gi][0]; mm = m
            else:
                u = self.sat[gi][0]
                tj = next((t for t in range(self.nu) if m[t] >= 1), None)
                assert tj is not None, "saturation coefficient of v-degree 0"
                mm = list(m); mm[tj] -= 1; mm = tuple(mm); ab = (u, self.P.J[tj])
            out.setdefault(ab, {})
            out[ab][mm] = (out[ab].get(mm, 0) + sol[c]) % PR
        return out

    def D_of_lift(self, a, b, beta):
        """(D_ab beta~)|_P for beta a poly on (P,z), beta~ its Pluecker lift"""
        out = {}
        for m, c in beta.items():
            # beta~ monomial = prod_t (s_t p_t)^{m_t} z^alpha ; D_ab acts on the p's
            fac = []
            coef = c
            for t in range(self.nu):
                pq, s = self.var_pair[t]
                for _ in range(m[t]): fac.append(pq); coef = coef * s % PR
            alpha = m[self.nu:]
            for t in range(len(fac)):
                rest = fac[:t] + fac[t + 1:]
                for s2, (i2, j2) in D_pair(a, b, fac[t][0], fac[t][1]):
                    x = self.P.restrict_pair(i2, j2)
                    if x is None: continue
                    e = [0] * self.nu; sg = s2 * x[1]
                    e[x[0]] += 1
                    ok = True
                    for pq in rest:
                        y = self.P.restrict_pair(*pq)
                        e[y[0]] += 1; sg *= y[1]
                    mm = tuple(e) + tuple(alpha)
                    out[mm] = (out.get(mm, 0) + coef * sg) % PR
        return {m: v for m, v in out.items() if v}

    def psi_full(self, Hjet):
        h0, hl = Hjet
        tot1 = {}
        hl = {l: dict(q) for l, q in hl.items()}
        if h0:
            div = self.divide(h0)
            for (a, b), beta in div.items():
                tot1 = padd(tot1, self.D_of_lift(a, b, beta))
                d0, dl = self.DF_jet(a, b)
                for l, q in dl.items():
                    hl[l] = padd(hl.get(l, {}), pmul(beta, q), -1)
        val = self.phi(tot1) if tot1 else 0
        for l, q in hl.items():
            if q: val += self.psi_lG(l, q)
        return val % PR


class SecondFull(Second):
    def __init__(self, T, seed=3):
        super().__init__(T, seed)
        self.psis = [PlanePsiFull(T, 0), PlanePsiFull(T, 1)]

    def jets(self, pi, poly):
        return self.psis[pi].jet.of_poly(poly)

    def coker_extra(self, lam):
        """cokernel directions of dPhi_lambda that are combinations of the pure monomials BP (right kernel)"""
        M = self.M1 + self.M2 * lam
        Xk, nk = M.nullspace()
        out = []
        for c in range(nk):
            vec = [int(Xk[i, c]) for i in range(M.ncols())]
            out.append(vec_to_poly(self.BP, vec))
        return out

    def II_full(self, lam, A, Ps):
        Apoly = vec_to_poly(self.BA, A)
        vals = []
        jA = [self.jets(0, Apoly), self.jets(1, Apoly)]
        for P in Ps:
            v = 0
            for pi, w in ((0, 1), (1, lam)):
                jP = self.jets(pi, P)
                H = Jet.mul(Jet.mul(jP, jA[pi]), jA[pi])
                v += w * self.psis[pi].psi_full(H)
            vals.append(v % PR)
        return vals
