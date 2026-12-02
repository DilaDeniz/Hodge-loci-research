# Sanity test at a split-Jacobian point f = sum_i F_i(x_{2i},x_{2i+1}) (random binary forms):
# R = ⊗ R_i, R_i = C[x,y]/(dF_i). Random non-tensor omega in R_sigma (sums of products of local pieces,
# plus random linear combos), compute h_A(1)=rank(R_1->R_{s+1}), h_A(d)=rank(R_d->R_{s+d}); check h(d) >= Lambda(h(1)).
import random, itertools, sys
from flint import nmod_mat
from ladder import Lambda, clin
p = 1000003
def binmonos(t): return [(t-a,a) for a in range(t+1)]
class Local:
    def __init__(self, d, seed):
        rnd=random.Random(seed); e=d-1
        F=[rnd.randrange(1,p) for _ in range(d+1)]  # F = sum F[a] x^{d-a} y^a
        dx=[(F[a]*(d-a))%p for a in range(d)]   # coeff of x^{e-a} y^a
        dy=[(F[a+1]*(a+1))%p for a in range(d)]
        self.top=2*(e-1); self.d=d; self.e=e
        self.basis={}; self.red={}
        # degree t: J_t = span{ x^{t-e-b} y^b * dx, ... * dy }
        for t in range(0, self.top+1+e+2):
            mons=binmonos(t); n=len(mons); idx={mm:i for i,mm in enumerate(mons)}
            rows=[]
            if t>=e:
                for b in range(t-e+1):
                    for G in (dx,dy):
                        v=[0]*n
                        for a in range(e+1):
                            mm=(e-a+(t-e-b), a+b); v[idx[mm]]=(v[idx[mm]]+G[a])%p
                        rows.append(v)
            # row-reduce J_t, pick standard monomials as complement (columns without pivots)
            if rows:
                M=nmod_mat(len(rows),n,[x for r in rows for x in r],p); M=M.rref()[0]
                piv=[]; R=[]
                for i in range(M.nrows()):
                    row=[int(M[i,j]) for j in range(n)]
                    if any(row):
                        j=next(j for j in range(n) if row[j]); piv.append(j); R.append(row)
            else: piv=[]; R=[]
            std=[j for j in range(n) if j not in piv]
            self.basis[t]=[mons[j] for j in std]
            # reduction: monomial mons[j] -> vector in std basis
            redt={}
            for j in range(n):
                v={}
                if j in std: v[std.index(j)]=1
                else:
                    row=R[piv.index(j)]
                    for jj in std:
                        if row[jj]: v[std.index(jj)]=(-row[jj])%p
                redt[mons[j]]=v
            self.red[t]=redt
    def dim(self,t): return len(self.basis.get(t,[])) if 0<=t<=self.top else 0
    def mul(self, a_vec, ta, b_vec, tb):
        # vectors in std bases of degrees ta, tb -> vector in degree ta+tb
        t=ta+tb
        if t>self.top: return {}
        out={}
        for i,ca in a_vec.items():
            ma=self.basis[ta][i]
            for j,cb in b_vec.items():
                mb=self.basis[tb][j]
                mm=(ma[0]+mb[0],ma[1]+mb[1])
                for k,c in self.red[t][mm].items():
                    out[k]=(out.get(k,0)+ca*cb*c)%p
        return {k:v for k,v in out.items() if v}
def comps(n, total, caps):
    if n==0:
        if total==0: yield ()
        return
    for a in range(0, min(total,caps)+1):
        for r in comps(n-1,total-a,caps): yield (a,)+r
def test(m,d,ntrials=6,seed=0):
    rnd=random.Random(seed)
    loc=[Local(d, seed*100+i) for i in range(m+1)]
    e=d-1; sig=(m+1)*(e-1); top=2*(e-1)
    def graded_basis(t):
        B=[]
        for c in comps(m+1,t,top):
            for idxs in itertools.product(*[range(loc[i].dim(c[i])) for i in range(m+1)]):
                B.append((c,idxs))
        return B
    def mult_matrix(omega, t):
        # omega: list of (coef, [(deg_i, vec_i)]) products; map R_t -> R_{sig+t}
        src=graded_basis(t); tgt=graded_basis(sig+t); tid={b:i for i,b in enumerate(tgt)}
        rows=[]
        for (c,idxs) in src:
            out={}
            for (coef,factors) in omega:
                vec={():coef}  # partial tensor
                cur=[]
                ok=True; res=[]
                for i,(di,vi) in enumerate(factors):
                    r=loc[i].mul({idxs[i]:1}, c[i], vi, di)
                    if not r: ok=False; break
                    res.append((c[i]+di, r))
                if not ok: continue
                for combo in itertools.product(*[list(r.items()) for (_,r) in res]):
                    key=(tuple(dg for (dg,_) in res), tuple(k for (k,_) in combo))
                    val=coef
                    for (_,cc) in combo: val=val*cc%p
                    j=tid[key]; out[j]=(out.get(j,0)+val)%p
            row=[0]*len(tgt)
            for j,v in out.items(): row[j]=v
            rows.append(row)
        M=nmod_mat(len(rows),len(tgt),[x for r in rows for x in r],p)
        return M.rank()
    results=[]
    for trial in range(ntrials):
        nterms=rnd.choice([1,2,2,3])
        omega=[]
        for _ in range(nterms):
            # random degree split summing to sigma with each <= top
            while True:
                c=[rnd.randint(0,top) for _ in range(m+1)]
                if sum(c)==sig: break
            factors=[]
            for i in range(m+1):
                dimi=loc[i].dim(c[i])
                vi={k:rnd.randrange(1,p) for k in range(dimi) if rnd.random()<0.8} or {0:1}
                factors.append((c[i],vi))
            omega.append((rnd.randrange(1,p),factors))
        h1=mult_matrix(omega,1); hd=mult_matrix(omega,d)
        lam=Lambda(m,d,h1)
        results.append((nterms,h1,hd,lam))
        print(f"  d={d} m={m} terms={nterms}: h(1)={h1:3d} h(d)={hd:4d} Lambda(h(1))={lam:4d}  {'OK' if hd>=lam else 'VIOLATION'}", flush=True)
    return results
if __name__=="__main__":
    for (m,d,nt) in [(2,4,8),(3,4,8),(2,6,6),(4,3,6),(5,3,4)]:
        print(f"split point, d={d}, m={m}, c_lin={clin(m,d)}")
        test(m,d,nt,seed=m*10+d)
