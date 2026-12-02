#!/usr/bin/env python3
"""
End^*(Q) for a graded matrix factorization Q of a homogeneous f, over F_p.

Q: F1 --delta1--> F0 --delta0--> F1(d),  delta1*delta0 = f*I, delta0*delta1 = f*I.
F0 = sum_i S(-alpha_i), F1 = sum_j S(-beta_j).

For each internal degree t we compute
  H^ev_t  = Hom_{HMF}(Q, Q(t))        (even maps of degree t modulo homotopy)
  H^odd_t = Hom_{HMF}(Q, Q(t)[1])     (odd maps of the type of delta, shifted by t)
and the image of S_t -> H^ev_t, g -> [g*id].

Q is called PURE if S -> End^*(Q) is onto in every degree and parity
(so H^odd = 0 and End^*(Q) = S/Ann(Q)).  Q is TIGHT (in degree d) if
S_d -> H^ev_d is onto and dim H^ev_d = dim (A_tau)_d.

Polynomials: dict {exponent tuple: coeff mod P}.
"""
import itertools, random, sys
from flint import nmod_mat

P = 32003

# ---------- polynomial helpers ----------
def monos(n, t):
    if t < 0:
        return []
    out = []
    for c in itertools.combinations_with_replacement(range(n), t):
        e = [0] * n
        for i in c:
            e[i] += 1
        out.append(tuple(e))
    return out

def padd(a, b, s=1):
    r = dict(a)
    for k, v in b.items():
        r[k] = (r.get(k, 0) + s * v) % P
        if r[k] == 0:
            del r[k]
    return r

def pmul(a, b):
    r = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            k = tuple(x + y for x, y in zip(ka, kb))
            r[k] = (r.get(k, 0) + va * vb) % P
    return {k: v for k, v in r.items() if v}

def pscale(a, c):
    return {k: (v * c) % P for k, v in a.items() if (v * c) % P}

def pdeg(a):
    return {sum(k) for k in a}

def rand_form(n, t, rng):
    return {m: rng.randrange(1, P) for m in monos(n, t)}

def mono(e):
    return {tuple(e): 1}

def matmul(A, B):
    n, k, m = len(A), len(B), len(B[0])
    C = [[{} for _ in range(m)] for _ in range(n)]
    for i in range(n):
        for j in range(m):
            acc = {}
            for l in range(k):
                if A[i][l] and B[l][j]:
                    acc = padd(acc, pmul(A[i][l], B[l][j]))
            C[i][j] = acc
    return C

def det(M):
    n = len(M)
    if n == 1:
        return M[0][0]
    acc = {}
    for j in range(n):
        if not M[0][j]:
            continue
        minor = [row[:j] + row[j + 1:] for row in M[1:]]
        acc = padd(acc, pmul(M[0][j], det(minor)), (-1) ** j)
    return acc

def adjugate(M):
    n = len(M)
    adj = [[{} for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(n):
            minor = [row[:j] + row[j + 1:] for k, row in enumerate(M) if k != i]
            adj[j][i] = pscale(det(minor), (-1) ** (i + j) % P) if minor else {(): 1}
    return adj

def pfaff(M):
    n = len(M)
    if n == 0:
        return {tuple([0] * NVARS_GLOBAL[0]): 1}
    acc = {}
    for j in range(1, n):
        if not M[0][j]:
            continue
        idx = [k for k in range(n) if k not in (0, j)]
        sub = [[M[a][b] for b in idx] for a in idx]
        acc = padd(acc, pmul(M[0][j], pfaff(sub)), (-1) ** (j + 1))
    return acc

NVARS_GLOBAL = [0]

# ---------- the Hom complex ----------
class MF:
    def __init__(self, n, d, alpha, beta, d1, d0, name=""):
        self.n, self.d, self.alpha, self.beta = n, d, alpha, beta
        self.d1, self.d0, self.name = d1, d0, name
        self.r0, self.r1 = len(alpha), len(beta)

    def check(self):
        I0 = matmul(self.d1, self.d0)
        I1 = matmul(self.d0, self.d1)
        f = I0[0][0]
        ok = all((I0[i][j] == (f if i == j else {})) for i in range(self.r0) for j in range(self.r0))
        ok &= all((I1[i][j] == (f if i == j else {})) for i in range(self.r1) for j in range(self.r1))
        return ok, f

    # basis of even maps of degree t: list of (block, row, col, mono)
    def ev_basis(self, t):
        B = []
        for i in range(self.r0):
            for k in range(self.r0):
                for m in monos(self.n, t + self.alpha[k] - self.alpha[i]):
                    B.append(('p0', i, k, m))
        for j in range(self.r1):
            for l in range(self.r1):
                for m in monos(self.n, t + self.beta[l] - self.beta[j]):
                    B.append(('p1', j, l, m))
        return B

    # odd maps of degree t: psi1: F1 -> F0(t) entry (i,j) deg t+beta_j-alpha_i ;
    # psi0: F0 -> F1(t+d) entry (j,i) deg t+d+alpha_i-beta_j
    def odd_basis(self, t):
        B = []
        for i in range(self.r0):
            for j in range(self.r1):
                for m in monos(self.n, t + self.beta[j] - self.alpha[i]):
                    B.append(('q1', i, j, m))
        for j in range(self.r1):
            for i in range(self.r0):
                for m in monos(self.n, t + self.d + self.alpha[i] - self.beta[j]):
                    B.append(('q0', j, i, m))
        return B

    def D_ev(self, t):
        """matrix rows = ev basis(t), columns = odd basis(t)"""
        src, tgt = self.ev_basis(t), self.odd_basis(t)
        index = {b: k for k, b in enumerate(tgt)}
        acc = {}
        for r, (blk, a, b, m) in enumerate(src):
            xm = mono(m)
            contrib = []  # (block, row, col, poly, sign)
            if blk == 'p0':   # phi0 = E_{a,b} x^m  (F0 -> F0(t))
                # part1 (q1): delta1*phi1 - phi0*delta1 -> -x^m * delta1[b, j] at (a, j)
                for j in range(self.r1):
                    if self.d1[b][j]:
                        contrib.append(('q1', a, j, pmul(xm, self.d1[b][j]), -1))
                # part2 (q0): delta0*phi0 - phi1*delta0 -> delta0[j, a] x^m at (j, b)
                for j in range(self.r1):
                    if self.d0[j][a]:
                        contrib.append(('q0', j, b, pmul(self.d0[j][a], xm), 1))
            else:             # phi1 = E_{a,b} x^m  (F1 -> F1(t))
                for i in range(self.r0):
                    if self.d1[i][a]:
                        contrib.append(('q1', i, b, pmul(self.d1[i][a], xm), 1))
                for i in range(self.r0):
                    if self.d0[b][i]:
                        contrib.append(('q0', a, i, pmul(xm, self.d0[b][i]), -1))
            for (bk, rr, cc, poly, s) in contrib:
                for mm, v in poly.items():
                    key = (r, index[(bk, rr, cc, mm)])
                    acc[key] = (acc.get(key, 0) + s * v) % P
        return build(len(src), len(tgt), acc), src, tgt

    def D_odd(self, t):
        """rows = odd basis(t), columns = ev basis(t+d)"""
        src, tgt = self.odd_basis(t), self.ev_basis(t + self.d)
        index = {b: k for k, b in enumerate(tgt)}
        acc = {}
        for r, (blk, a, b, m) in enumerate(src):
            xm = mono(m)
            contrib = []
            if blk == 'q1':   # psi1 = E_{a,b} x^m : F1 -> F0(t), a in rows of F0, b in F1
                # psi1*delta0 : F0 -> F0(t+d): (a, i) gets x^m delta0[b, i]
                for i in range(self.r0):
                    if self.d0[b][i]:
                        contrib.append(('p0', a, i, pmul(xm, self.d0[b][i])))
                # delta0*psi1 : F1 -> F1(t+d): (j, b) gets delta0[j, a] x^m
                for j in range(self.r1):
                    if self.d0[j][a]:
                        contrib.append(('p1', j, b, pmul(self.d0[j][a], xm)))
            else:             # psi0 = E_{a,b} x^m : F0 -> F1(t+d), a in F1, b in F0
                # delta1*psi0 : F0 -> F0(t+d): (i, b) gets delta1[i, a] x^m
                for i in range(self.r0):
                    if self.d1[i][a]:
                        contrib.append(('p0', i, b, pmul(self.d1[i][a], xm)))
                # psi0*delta1 : F1 -> F1(t+d): (a, j) gets x^m delta1[b, j]
                for j in range(self.r1):
                    if self.d1[b][j]:
                        contrib.append(('p1', a, j, pmul(xm, self.d1[b][j])))
            for (bk, rr, cc, poly) in contrib:
                for mm, v in poly.items():
                    key = (r, index[(bk, rr, cc, mm)])
                    acc[key] = (acc.get(key, 0) + v) % P
        return build(len(src), len(tgt), acc), src, tgt

    def id_vectors(self, t):
        """rows: g*id for g in monomials of degree t, in ev basis(t)"""
        basis = self.ev_basis(t)
        index = {b: k for k, b in enumerate(basis)}
        ms = monos(self.n, t)
        M = nmod_mat(len(ms), len(basis), P)
        for r, m in enumerate(ms):
            for i in range(self.r0):
                M[r, index[('p0', i, i, m)]] = 1
            for j in range(self.r1):
                M[r, index[('p1', j, j, m)]] = 1
        return M


def build(nr, nc, acc):
    flat = [0] * (nr * nc)
    for (i, j), v in acc.items():
        if v:
            flat[i * nc + j] = v
    if nr == 0 or nc == 0:
        return nmod_mat(nr, nc, P)
    return nmod_mat(nr, nc, flat, P)


def rank(M):
    if M.nrows() == 0 or M.ncols() == 0:
        return 0
    return M.rank()


def stack(A, B):
    if A.nrows() == 0:
        return B
    if B.nrows() == 0:
        return A
    flat = [int(x) for x in A.entries()] + [int(x) for x in B.entries()]
    return nmod_mat(A.nrows() + B.nrows(), A.ncols(), flat, P)


def end_star(Q, tev, todd, verbose=True):
    """returns dict t -> (dim H^ev_t, dim image S_t), t -> dim H^odd_t"""
    cache_ev, cache_odd = {}, {}

    def Dev(t):
        if t not in cache_ev:
            cache_ev[t] = Q.D_ev(t)
        return cache_ev[t]

    def Dodd(t):
        if t not in cache_odd:
            cache_odd[t] = Q.D_odd(t)
        return cache_odd[t]

    ev, od = {}, {}
    for t in tev:
        Me, src, _ = Dev(t)
        Mo, osrc, _ = Dodd(t - Q.d)
        dimE = len(src)
        re = rank(Me)
        ro = rank(Mo)
        h = dimE - re - ro
        idv = Q.id_vectors(t)
        rimg = rank(stack(Mo, idv)) - ro if dimE else 0
        ev[t] = (h, rimg)
        if verbose:
            print(f"  even t={t:3d}: dim E={dimE:6d}  H^ev={h:5d}  image of S_t={rimg:5d}", flush=True)
    for t in todd:
        Mo, src, _ = Dodd(t)
        Me, _, _ = Dev(t)
        dimO = len(src)
        h = dimO - rank(Mo) - rank(Me)
        od[t] = h
        if verbose:
            print(f"  odd  t={t:3d}: dim E={dimO:6d}  H^odd={h:5d}", flush=True)
    return ev, od
