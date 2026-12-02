# Exact codim of fake stratum F_{k0} = GL . L_{k0} at a random point of L_{k0}:
# tangent = L_{k0} + span{x_i d_j f}. Compare with phi(k0). Exact arithmetic mod p.
import sys, random, itertools
from math import comb
from flint import nmod_mat
p = 1000003
def monos(n, d):
    if n == 0:
        return [()] if d == 0 else []
    out=[]
    for a in range(d, -1, -1):
        for r in monos(n-1, d-a): out.append((a,)+r)
    return out
def run(m, d, k0, seed=1):
    random.seed(seed)
    N = 2*m+2
    # variables: x' = 0..a-1 (a=m+1-k0), x'' = a..m, y_J = m+1..m+a, y_Jc = m+1+a..2m+1
    a = m+1-k0
    xp = list(range(0,a)); xpp = list(range(a,m+1)); yJ = list(range(m+1,m+1+a)); yJc=list(range(m+1+a,N))
    Md = monos(N,d); idx = {mm:i for i,mm in enumerate(Md)}
    def allowed(mm):
        ydeg = sum(mm[i] for i in range(m+1,N))
        if ydeg == 0:
            return all(mm[i]==0 for i in xpp)
        if ydeg == 1:
            return all(mm[i]==0 for i in yJ)
        return True
    L = [mm for mm in Md if allowed(mm)]
    f = {mm: random.randrange(1,p) for mm in L}
    rows = []
    for mm in L:
        v = [0]*len(Md); v[idx[mm]] = 1; rows.append(v)
    for i in range(N):
        for j in range(N):
            v=[0]*len(Md)
            for mm,c in f.items():
                if mm[j]==0: continue
                nm=list(mm); nm[j]-=1; nm[i]+=1
                v[idx[tuple(nm)]] = (v[idx[tuple(nm)]] + c*mm[j])%p
            rows.append(v)
    M = nmod_mat(len(rows), len(Md), [x for r in rows for x in r], p)
    rk = M.rank()
    codim = len(Md)-rk
    cl = comb(m+d,m)-(m+1)**2
    ph = (comb(m+d,m)-(comb(m-k0+d,m-k0) if m-k0>=0 else 0)) + (m+1-k0)*comb(m+d-1,m) - (2*(m+1)**2-k0**2)
    return codim, ph, cl
for (m,d) in [(2,4),(3,3),(3,4),(2,6),(5,3)]:
    for k0 in range(0,m+2):
        codim, ph, cl = run(m,d,k0)
        print(f"m={m} d={d} k0={k0}: codim F_k0 (computed) = {codim:4d}   phi(k0) = {ph:4d}   c_lin = {cl}   {'== phi' if codim==ph else '!= phi'}", flush=True)
