"""Double planes (k = 1, c = 1) branched in degree 2e: the obstruction along P0 = x_a x_b x_p^(e-5) (exact mod p).
Prediction (localisation at the common point p): II(lambda) = H(p) Q(p) / (2 eps_1) * lambda (lambda - 1), Q = x_p^(e-5),
in the normalisation phi_1(P E1) = P(p).  usage: python3 dc_plane_kappa.py e [seeds...]"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ci_obstr as O
from ci_planes import PR, pmul, padd, nmod_mat
from dc_planes import TwoPlanesDC

def run(e, seed):
    X = TwoPlanesDC(e, 1, 1, seed)
    Ps, As, M1, M2 = X.dphi()
    nP, nA = len(Ps), len(As)
    a, b, p = X.A[0], X.B[0], X.C[0]
    ip = next(i for i, m in enumerate(Ps) if m[p] == e - 3)
    K1, K2 = O.kernel(M1), O.kernel(M2)
    n1, n2 = len(K2), len(K1)
    MK2 = [O.matvec(M1, v) for v in K2]; MK1 = [O.matvec(M2, v) for v in K1]
    Cm = nmod_mat(nP, n1 + n2, PR)
    for i in range(nP):
        for j in range(n1): Cm[i, j] = MK2[j][i]
        for j in range(n2): Cm[i, n1 + j] = (-MK1[j][i]) % PR
    for sv in O.kernel(Cm):
        e1 = [sum(sv[j] * K2[j][t] for j in range(n1)) % PR for t in range(nA)]
        img = O.matvec(M1, e1)
        if img[ip]: break
    e2 = [sum(sv[n1 + j] * K1[j][t] for j in range(n2)) % PR for t in range(nA)]
    sc = pow(img[ip], PR - 2, PR)
    E1 = O.vec_to_poly([x * sc for x in e1], As); E2 = O.vec_to_poly([x * sc for x in e2], As)
    nv = X.nv
    P0 = {tuple((1 if s in (a, b) else 0) + ((e - 5) if s == p else 0) for s in range(nv)): 1}
    out = []
    for (Ea, Eb) in ((E1, E1), (E1, E2), (E2, E2)):
        PQ = pmul(P0, pmul(Ea, Eb)); out.append((X.P1.theta1(PQ), X.P2.theta1(PQ)))
    t11, t12, t22 = out
    co = [x % PR for x in (t22[0], -2 * t12[0] + t22[1], t11[0] - 2 * t12[1], t11[1])]
    Hp = X.H.get(tuple((e if s == p else 0) for s in range(nv)), 0)
    ratio = co[2] * pow(Hp, PR - 2, PR) % PR
    half = pow(2, PR - 2, PR)
    print(f"e={e} seed={seed}: II along x_a x_b x_p^(e-5) = {[O.sgn(x) for x in co]} (l^0..l^3); root 1: {(co[1] + co[2]) % PR == 0 and co[0] == co[3] == 0};"
          f" coefficient / H(p) = {O.sgn(ratio)}  (= +1/2: {ratio == half}, = -1/2: {ratio == PR - half})", flush=True)

if __name__ == "__main__":
    e = int(sys.argv[1])
    for s in (sys.argv[2:] or ['1', '2']): run(e, int(s))
