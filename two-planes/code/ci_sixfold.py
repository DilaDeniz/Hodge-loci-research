"""(2,3) sixfolds in P^8 with two 3-planes: structure of II(lambda) (exact mod p).
c = 2 (3-planes meeting in a line): II = lambda(lambda + 1) Q, Q: C^2 -> C^38; resultant of two components.
c = 3 (meeting in a point):        II = lambda(lambda - 1) kappa, kappa != 0.
c = 4 (disjoint):                  II = lambda(lambda a + b) with a, b in the cokernel; a, b independent, so II != 0 for every lambda != 0.
usage: python3 ci_sixfold.py [seed]"""
import sys, io, contextlib
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import ci_obstr as O
from ci_planes import PR, nmod_mat

def quiet(f, *a):
    with contextlib.redirect_stdout(io.StringIO()):
        return f(*a)

seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
X, pairs, res = quiet(O.run, [2, 3], 3, 4, seed)
a = [co[2] for co in res.values()]; b = [co[1] for co in res.values()]
extra = [co for co in res.values() if co[0] or co[3]]
rk = nmod_mat(2, len(a), a + b, PR).rank()
print(f"c=4 seed={seed}: {len(a)} cokernel components, II = l (l a + b): constant/cubic terms vanish: {not extra}; rank(a, b) = {rk}"
      f"  -> II(lambda) != 0 for every lambda != 0: {rk == 2}", flush=True)
X, pairs, res = quiet(O.run, [2, 3], 3, 3, seed)
nz = sum(1 for co in res.values() if any(co)); ok = all((co[0], co[3]) == (0, 0) and (co[1] + co[2]) % PR == 0 for co in res.values())
print(f"c=3 seed={seed}: II = l(l-1) kappa in all {len(res)} components: {ok}; kappa nonzero in {nz} components", flush=True)
X, pairs, res = quiet(O.run, [2, 3], 3, 2, seed)
Q = {}
for (ip, i, j), co in res.items(): Q.setdefault(ip, {})[(i, j)] = co[2]
ok = all((co[0], co[3]) == (0, 0) and (co[2] - co[1]) % PR == 0 for co in res.values())
forms = [(Q[ip][(0, 0)], 2 * Q[ip][(0, 1)] % PR, Q[ip][(1, 1)]) for ip in sorted(Q)]
forms = [f for f in forms if any(f)]
(a1, b1, c1), (a2, b2, c2) = forms[:2]
r_ = ((a1 * c2 - a2 * c1) ** 2 - (a1 * b2 - a2 * b1) * (b1 * c2 - b2 * c1)) % PR
print(f"c=2 seed={seed}: II = l(l+1) Q in all components: {ok}; {len(forms)} nonzero components; resultant of two of them = {r_} (nonzero: {r_ != 0})", flush=True)
