"""Scan: two linear k-spaces on complete intersections X = Gr(2,n) ∩ (d_1..d_r) of dimension 2k (exact mod p).

For each type and each GL_n-orbit of a pair of planes (sigma/rho, coordinate representatives):
  validity: plane rings have a 1-dim socle in (k,b) and the pairing is injective on the (1,0) side
            (so ker M_j = T V_{Pi_j}); optionally dim R_(k-1,b) = h^{k+1,k-1} (jacring_gr.py);
  computed: codim T V_Z, rank dPhi for generic lambda, excess, exceptional lambda (rank jumps);
  formula:  linkage form of Theorem E_Gr (Gorenstein closure), and the kappa-proportionality (CI shape).
usage: python3 scan_gr.py n d1,...,dr [--jac]"""
import sys, time
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from grci import *
from twoplanes_gr import TwoPlanes
from linkage_gr import Linkage, exceptional_lambdas
from explore import pairing


def orbits(n, k):
    """coordinate representatives of GL_n-orbits of pairs of linear k-spaces in Gr(2,n) (a useful subset)"""
    out = {}
    V1 = list(range(1, k + 2))                                  # Pi1 = (e0, <e0..e_{k+1}>)
    # common vertex, dim(V1 ∩ V2) = dd  (c = k + 2 - dd)
    for dd in range(k + 1, 0, -1):
        extra = k + 1 - (dd - 1)                                # new directions outside V1
        if k + 2 + extra > n: continue
        J2 = list(range(1, dd)) + list(range(k + 2, k + 2 + extra))
        c = k + 2 - dd
        out[f'ss-cv-c{c}'] = [('s', 0, V1), ('s', 0, J2)]
    # different vertices, point: Pi2 = (e1, V2) with e0 in V2; overlap of V2 with V1 beyond <e0,e1>
    for t in range(0, k):                                       # t extra directions shared with V1
        newd = k - t
        if k + 2 + newd > n: continue
        J2 = [0] + list(range(2, 2 + t)) + list(range(k + 2, k + 2 + newd))
        out[f'ss-pt-t{t}'] = [('s', 0, V1), ('s', 1, J2)]
    # disjoint: e1 in V1, e0 not in V2
    for t in range(0, k + 1):
        newd = k + 1 - t
        if k + 2 + newd > n: continue
        J2 = list(range(2, 2 + t)) + list(range(k + 2, k + 2 + newd))
        if len(J2) != k + 1: continue
        out[f'ss-dj-a{t}'] = [('s', 0, V1), ('s', 1, J2)]
    if k == 2:
        out['rr-pt'] = [('r', (0, 1, 2)), ('r', (0, 1, 3))]
        if n >= 5: out['rr-dj1'] = [('r', (0, 1, 2)), ('r', (0, 3, 4))]
        if n >= 6: out['rr-dj0'] = [('r', (0, 1, 2)), ('r', (3, 4, 5))]
        out['sr-line'] = [('s', 0, [1, 2, 3]), ('r', (0, 1, 2))]
        if n >= 5: out['sr-pt'] = [('s', 0, [1, 2, 3]), ('r', (0, 1, 4))]
        if n >= 5: out['sr-dj2'] = [('s', 0, [1, 2, 3]), ('r', (1, 2, 4))]
        if n >= 6: out['sr-dj1'] = [('s', 0, [1, 2, 3]), ('r', (1, 4, 5))]
        if n >= 7: out['sr-dj0'] = [('s', 0, [1, 2, 3]), ('r', (4, 5, 6))]
    return out


def validity(T):
    X = T.X; k, b = X.k, X.b
    ok = True; info = []
    for pi in range(2):
        R = T.rings[pi]
        d10 = R.quot_dim(1, 0); dkb1 = R.quot_dim(k - 1, b)
        A1, Ap, B = pairing(X, pi, R, T.phis[pi])
        rk = B.rank()
        info.append(f"{X.planes[pi].kind}:R10={d10},Rk-1={dkb1},pair={rk}")
        if rk != d10: ok = False
    return ok, ";".join(info)


def scan(n, degs, names=None, seed=1, jac=False):
    r = len(degs); k = (2 * (n - 2) - r) // 2
    from hodge_gr import hodge
    dim, chi, row, van = hodge(n, degs)
    hk = van[k - 1] if k >= 1 else None                    # h^{k+1,k-1} (row is symmetric)
    jtxt = ""
    if jac:
        from jacring_gr import JacGr
        G = JacGr(n, degs)
        jd = G.R_dim(k - 1)
        jtxt = f", dim R_(k-1,b)={jd} ({'=' if jd == hk else '!='} h)"
    print(f"### Gr(2,{n}) ∩ {tuple(degs)}: dim {2 * k}, h^(k+1,k-1)={hk}, middle row {row}{jtxt}", flush=True)
    O = orbits(n, k)
    rows = []
    for nm in (names or O):
        t0 = time.time()
        try:
            T = TwoPlanes(n, degs, O[nm], seed)
        except AssertionError as e:
            print(f"  {nm:10s}: plane ring not Gorenstein in (k,b) ({e})", flush=True); continue
        ok, info = validity(T)
        cz, r1, r2, ex = T.excess()
        BA, BP, (M1, M2) = T.Mmats()
        rg, exc = exceptional_lambdas(M1, M2)
        Lk = Linkage(T)
        th, N = Lk.thetas()
        kappa = Lk.proportional(th) if th and th[0] else None
        lf = Lk.excess_lambda(7, th)[0]
        lfc = {lam: Lk.excess_lambda(lam, th)[0] for lam in exc}
        exg = cz - rg
        agree = (lf == exg) and all(lfc[l] == cz - (M1 + M2 * l).rank() for l in exc)
        print(f"  {nm:10s} {O[nm]}: valid={ok} [{info}]; rank M_j={r1},{r2}; codim TV_Z={cz}; rank dPhi={rg};"
              f" excess={exg}; jumps {dict((l, cz - (M1 + M2 * l).rank()) for l in exc)};"
              f" formula {lf}/{list(lfc.values())} agree={agree}; kappa {'yes' if kappa else 'no'}"
              f" ({time.time() - t0:.1f}s)", flush=True)
        rows.append((nm, ok, cz, rg, exg, exc, agree, kappa is not None))
    return rows


if __name__ == "__main__":
    n = int(sys.argv[1]); degs = [int(t) for t in sys.argv[2].split(",")]
    jac = '--jac' in sys.argv
    names = [a for a in sys.argv[3:] if not a.startswith('--')] or None
    scan(n, degs, names, jac=jac)
