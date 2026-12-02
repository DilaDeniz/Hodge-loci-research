"""Second order for the borderline double covers: II(lambda) = lambda(lambda - lambda_c) Q, and Q has no nonzero zero
(two components with nonzero resultant) when the excess is 2; kappa != 0 when it is 1.
usage: python3 dc_second.py"""
import sys, io, contextlib, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.environ.setdefault('CI_MAXCOK', '60')
import ci_obstr as O
from dc_obstr import _Wrap
from ci_planes import PR
O.TwoPlanesCI = _Wrap

def quiet(f, *a):
    with contextlib.redirect_stdout(io.StringIO()):
        return f(*a)

sg = lambda x: x if x < PR // 2 else x - PR
for (e, k, c) in ((5, 1, 1), (6, 1, 1), (3, 2, 1), (4, 2, 1), (2, 3, 1), (2, 3, 2)):
    for seed in (1, 2):
        X, pairs, res = quiet(O.run, [e], k, c, seed)
        lc = (-1) ** (c + 1)
        form_ok = all(co[0] == 0 and co[3] == 0 and (co[1] + lc * co[2]) % PR == 0 for co in res.values())
        if len(pairs) == 1:
            nz = sum(1 for co in res.values() if co[2])
            print(f"e={e} k={k} c={c} seed={seed}: excess 1, II = l(l-{lc}) kappa: {form_ok}; kappa != 0 in {nz} components", flush=True)
        else:
            Q = {}
            for (ip, a, b), co in res.items(): Q.setdefault(ip, {})[(a, b)] = co[2]
            forms = [(Q[ip][(0, 0)], 2 * Q[ip][(0, 1)] % PR, Q[ip][(1, 1)]) for ip in sorted(Q)]
            forms = [f for f in forms if any(f)]
            from ci_planes import nmod_mat
            rkQ = nmod_mat(len(forms), 3, [x for f in forms for x in f], PR).rank() if forms else 0
            best = 1 if rkQ == 3 else 0
            for i in range(len(forms) if not best else 0):
                for j in range(i + 1, len(forms)):
                    (a1, b1, c1), (a2, b2, c2) = forms[i], forms[j]
                    r = ((a1 * c2 - a2 * c1) ** 2 - (a1 * b2 - a2 * b1) * (b1 * c2 - b2 * c1)) % PR
                    if r: best = r; break
                if best: break
            print(f"e={e} k={k} c={c} seed={seed}: excess 2, II = l(l-{lc}) Q: {form_ok}; rank of the coefficient matrix {rkQ}; no common nonzero zero: {best != 0}", flush=True)
