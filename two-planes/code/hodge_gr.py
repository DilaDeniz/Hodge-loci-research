"""Hodge numbers of a smooth complete intersection X = Gr(2,n) ∩ (d_1) ∩ ... ∩ (d_r), from the chi_y genus.

chi_y(X) = int_X prod Q_y(alpha_j), Q_y(a) = a (1 + y e^{-a}) / (1 - e^{-a}), alpha_j the Chern roots of T_X.
With T_Gr = S^v (x) V - S^v (x) S and Martin's integration formula (the abelian/non-abelian correspondence),
   int_Gr c(t1, t2) = 1/2 int_{P^{n-1} x P^{n-1}} c(t1, t2) * (t1 - t2)(t2 - t1),
so everything is a coefficient extraction on P^{n-1} x P^{n-1} (exact rationals, y specialised and interpolated).
usage: python3 hodge_gr.py n d1,d2,...   (prints the Hodge numbers of the middle row and the vanishing part)"""
import sys
from fractions import Fraction as Fr
from math import factorial, comb


def series_Q(y, N):
    """coefficients of Q_y(a) up to a^N"""
    num = [Fr(1 + y if j == 0 else y * (-1) ** j, factorial(j)) if j else Fr(1 + y) for j in range(N + 1)]
    num = [Fr(1 + y)] + [Fr(y * (-1) ** j, factorial(j)) for j in range(1, N + 1)]
    den = [Fr((-1) ** j, factorial(j + 1)) for j in range(N + 1)]
    q = []
    for j in range(N + 1):
        s = num[j] - sum(q[i] * den[j - i] for i in range(j))
        q.append(s / den[0])
    return q


def bmul(A, B, N):
    out = {}
    for (i, j), a in A.items():
        for (k, l), b in B.items():
            if i + k <= N and j + l <= N:
                out[(i + k, j + l)] = out.get((i + k, j + l), 0) + a * b
    return out


def subst_linear(q, c1, c2, N):
    """bivariate series of sum q_j (c1 t1 + c2 t2)^j, truncated at degree N in each variable"""
    out = {}
    for j, qj in enumerate(q):
        if not qj: continue
        for i in range(j + 1):
            if i <= N and j - i <= N:
                out[(i, j - i)] = out.get((i, j - i), 0) + qj * comb(j, i) * Fr(c1) ** i * Fr(c2) ** (j - i)
    return out


def binv(A, N):
    """inverse of a bivariate series with A[(0,0)] != 0"""
    a0 = A[(0, 0)]
    out = {}
    for tot in range(2 * N + 1):
        for i in range(max(0, tot - N), min(tot, N) + 1):
            j = tot - i
            if (i, j) == (0, 0):
                out[(0, 0)] = 1 / a0; continue
            s = 0
            for (k, l), a in A.items():
                if (k, l) == (0, 0) or k > i or l > j: continue
                s += a * out.get((i - k, j - l), 0)
            out[(i, j)] = -s / a0
    return out


def chi_y_value(n, degs, y):
    N = n - 1
    q = series_Q(y, 2 * N + 2)
    T = {(0, 0): Fr(1)}
    Q1 = subst_linear(q, 1, 0, N); Q2 = subst_linear(q, 0, 1, N)
    for _ in range(n):
        T = bmul(T, Q1, N); T = bmul(T, Q2, N)
    # divide by Q(0)^2 Q(t1-t2) Q(t2-t1), multiply by e = -(t1-t2)^2
    D = bmul(subst_linear(q, 1, -1, N), subst_linear(q, -1, 1, N), N)
    D = {kk: v * q[0] ** 2 for kk, v in D.items()}
    T = bmul(T, binv(D, N), N)
    for d in degs:
        Qd = subst_linear(q, d, d, N)
        T = bmul(T, binv(Qd, N), N)
        T = bmul(T, {(1, 0): Fr(d), (0, 1): Fr(d)}, N)
    T = bmul(T, {(2, 0): Fr(-1), (1, 1): Fr(2), (0, 2): Fr(-1)}, N)
    return T.get((N, N), 0) / 2


def interpolate(xs, ys):
    """Lagrange interpolation, returns coefficient list"""
    n = len(xs)
    coeffs = [Fr(0)] * n
    for i in range(n):
        num = [Fr(1)]
        den = Fr(1)
        for j in range(n):
            if j == i: continue
            num = [Fr(0)] + num
            for t in range(len(num) - 1):
                num[t] -= xs[j] * num[t + 1]
            den *= xs[i] - xs[j]
        for t in range(n):
            coeffs[t] += ys[i] * num[t] / den
    return coeffs


def betti_gr(n, p):
    """number of partitions of p in a 2 x (n-2) box"""
    return sum(1 for a in range(n - 1) for b in range(a + 1) if a + b == p)


def hodge(n, degs):
    r = len(degs)
    dim = 2 * (n - 2) - r
    pts = list(range(dim + 1))
    vals = [chi_y_value(n, degs, y) for y in pts]
    chi = interpolate([Fr(x) for x in pts], vals)
    chi = [int(c) if c.denominator == 1 else c for c in chi]
    row = []
    for p in range(dim + 1):
        if 2 * p == dim:
            row.append((-1) ** p * chi[p])
        else:
            amb = betti_gr(n, p if 2 * p < dim else dim - p)
            row.append((-1) ** p * chi[p] - amb)
    van = list(row)
    if dim % 2 == 0:
        van[dim // 2] -= betti_gr(n, dim // 2)
    return dim, chi, row, van


if __name__ == "__main__":
    n = int(sys.argv[1]); degs = [int(t) for t in sys.argv[2].split(",")]
    dim, chi, row, van = hodge(n, degs)
    print(f"Gr(2,{n}) ∩ {tuple(degs)}: dim {dim}; chi_y coefficients {chi}")
    print(f"  middle row h^(p,dim-p): {row}")
    print(f"  vanishing part:          {van}")
