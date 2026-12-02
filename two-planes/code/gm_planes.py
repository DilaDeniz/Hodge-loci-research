"""Two planes on a Gushel-Mukai fourfold X = Gr(2,5) ∩ P^8 ∩ Q: the lattice <s11, s2, P1, P2> and the discriminant
d(r, rr) of <s11, s2, r P1 + rr P2> (exact integers).
Plane data (P.s11, P.s2, P^2): sigma-plane (0, 1, 3), rho-plane (1, 0, 4), from Schubert calculus and
c_2(N_{P/X}) = c_2(N_{P/Gr}/(O(1)+O(2))).  P1.P2 = 1 (point), 0 (disjoint), -2 (line).
usage: python3 gm_planes.py"""
from fractions import Fraction
from itertools import product

def det(M):
    M = [[Fraction(x) for x in r] for r in M]; n = len(M); d = Fraction(1)
    for i in range(n):
        p = next((r for r in range(i, n) if M[r][i]), None)
        if p is None: return 0
        if p != i: M[i], M[p] = M[p], M[i]; d = -d
        d *= M[i][i]
        for r in range(i + 1, n):
            f = M[r][i] / M[i][i]
            for c in range(i, n): M[r][c] -= f * M[i][c]
    return int(d)

def chern_normal(kind):
    """c_1, c_2 of N_{P/X} in units of h, h^2, from c(T_Gr|P)/c(T_P)/((1+h)(1+2h))"""
    mul = lambda a, b: [a[0] * b[0], a[0] * b[1] + a[1] * b[0], a[0] * b[2] + a[1] * b[1] + a[2] * b[0]]
    def div(a, b):                      # a / b, b[0] = 1, truncated at h^2
        q0 = a[0]; q1 = a[1] - b[1] * q0; q2 = a[2] - b[1] * q1 - b[2] * q0
        return [q0, q1, q2]
    if kind == 'sigma':                 # S = O + O(-1), Q with c(Q) = 1/(1-h); T = Q + Q(1)
        cQ = [1, 1, 1]; cQ1 = [1, 1 + 3, 1 + 2 * 1 + 3]
        cT = mul(cQ, cQ1)
    else:                               # S = taut. on Gr(2,3), c(S^v) = 1+h+h^2, Q = O(1)+O^2; T = S^v(1) + 2 S^v
        cS = [1, 1, 1]; cS1 = [1, 1 + 2, 1 + 1 + 1]
        cT = mul(cS1, mul(cS, cS))
    cN = div(div(cT, [1, 3, 3]), [1, 3, 2])
    return cN[1], cN[2]

planes = {}
for kind, (a, b) in (('sigma', (0, 1)), ('rho', (1, 0))):
    c1, c2 = chern_normal(kind)
    planes[kind] = (a, b, c2)
    print(f"{kind}-plane: P.s11 = {a}, P.s2 = {b}, c(N_P/X) = 1 + ({c1})h + ({c2})h^2, P^2 = {c2};"
          f" d = {det([[2, 2, a], [2, 4, b], [a, b, c2]])}")
configs = [('sigma', 'sigma', 'line', -2), ('sigma', 'sigma', 'point', 1), ('sigma', 'sigma', 'disjoint', 0),
           ('rho', 'rho', 'point', 1), ('rho', 'rho', 'disjoint', 0),
           ('sigma', 'rho', 'line', -2), ('sigma', 'rho', 'point', 1), ('sigma', 'rho', 'disjoint', 0)]
print("\nconfiguration          d(r, rr) = A r^2 + B r rr + C rr^2   disc of <s11,s2,P1,P2>   d(1,1)  d(1,-1)")
for k1, k2, how, m in configs:
    (a1, b1, q1), (a2, b2, q2) = planes[k1], planes[k2]
    def d(r, rr):
        A_, B_ = r * a1 + rr * a2, r * b1 + rr * b2
        D_ = r * r * q1 + 2 * r * rr * m + rr * rr * q2
        return det([[2, 2, A_], [2, 4, B_], [A_, B_, D_]])
    A, C = d(1, 0), d(0, 1); B = d(1, 1) - A - C
    G4 = [[2, 2, a1, a2], [2, 4, b1, b2], [a1, b1, q1, m], [a2, b2, m, q2]]
    print(f"{k1:5s}-{k2:5s} {how:8s}   {A:3d} r^2 + {B:4d} r rr + {C:3d} rr^2          {det(G4):5d}              {d(1, 1):4d}   {d(1, -1):5d}")
# the quadric: two sigma-planes meeting in a line
a, b, q = planes['sigma']
v = [2 * a - 2 * 0 - (0), 0]
# P1 + P2 against x s11 + y s2:  2x + 2y = 2a,  2x + 4y = 2b
y = Fraction(2 * b - 2 * a, 2); x = Fraction(2 * a, 2) - y
D = 2 * q + 2 * (-2)
self = 2 * x * x + 4 * x * y + 4 * y * y
print(f"\nsigma-sigma meeting in a line: P1 + P2 has the intersection numbers of {x} s11 + {y} s2"
      f" and (P1+P2)^2 = {D} = ({x} s11 + {y} s2)^2 = {self}: so P1 + P2 = s2 - s11 (the sigma-quadric surface)")
