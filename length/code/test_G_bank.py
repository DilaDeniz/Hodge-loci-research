"""(G) test bank.  tau = sum c_j [Pi_j] for m-planes Pi_j in X (general position or meeting in P^k).
(G): S_{sigma+1} ⊂ <(I_tau)_{sigma-d}>.  We compute (I_tau)_t for t <= sigma-d by catalecticants and
write the generators to a Singular file; Singular computes dim (S/<...>)_{sigma+1}.  Also: dim K_t (t<d/2)."""
import sys, random, itertools, subprocess, json
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from common import *
SING = __import__('os').environ.get('SINGULAR', 'Singular')

def lin_restrict_poly(p, B, nv_small):
    """restrict polynomial p (dict on N vars) to the plane spanned by columns: x_k = sum_i B[k][i] t_i"""
    out={}
    for u,c in p.items():
        term={tuple([0]*nv_small):c}
        for k,e in enumerate(u):
            for _ in range(e):
                lin={tuple(1 if i==j else 0 for i in range(nv_small)):B[k][j] for j in range(nv_small) if B[k][j]%P}
                term=pmul(term,lin)
        out=padd(out,term)
    return {u:c%P for u,c in out.items() if c%P}

def solve_in_ideal(f, lins, N, d, rng):
    """write f = sum lins[i]*g_i with g_i in S_{d-1}; return g list (mod P)"""
    Md=list(mons(N,d)); idx={u:k for k,u in enumerate(Md)}
    cols=[]; labels=[]
    for i,l in enumerate(lins):
        for u in mons(N,d-1):
            cols.append(pmul(l,{u:1})); labels.append((i,u))
    A=flint.nmod_mat(len(Md),len(cols),P)
    for j,c in enumerate(cols):
        for w,v in c.items(): A[idx[w],j]=v%P
    b=flint.nmod_mat(len(Md),1,P)
    for w,v in f.items(): b[idx[w],0]=v%P
    # solve A x = b via augmented rref
    Aug=flint.nmod_mat(len(Md),len(cols)+1,P)
    for r in range(len(Md)):
        for j in range(len(cols)): Aug[r,j]=A[r,j]
        Aug[r,len(cols)]=b[r,0]
    R,rk=Aug.rref()
    x=[0]*len(cols)
    for r in range(rk):
        piv=next(j for j in range(len(cols)+1) if R[r,j])
        assert piv<len(cols), "f not in ideal"
        x[piv]=int(R[r,len(cols)])
    g=[{} for _ in lins]
    for j,(i,u) in enumerate(labels):
        if x[j]: g[i][u]=x[j]
    return g

def run(d,m,planes_spec,seed,lam=None):
    rng=random.Random(seed); N=2*m+2; sigma=(d-2)*(m+1)
    # planes: list of (m+1) linear forms each; given as list of N-vectors
    planes=planes_spec(N,m,rng)
    # f: random element of the intersection of the ideals in degree d
    Md=list(mons(N,d)); idx={u:k for k,u in enumerate(Md)}
    def ideal_basis(lins):
        rows=[]
        for l in lins:
            for u in mons(N,d-1): rows.append(pmul(l,{u:1}))
        M=flint.nmod_mat(len(rows),len(Md),P)
        for r,row in enumerate(rows):
            for w,v in row.items(): M[r,idx[w]]=v%P
        R,rk=M.rref(); return R,rk
    # intersection via nullspace of stacked complements
    import functools
    comps=[]
    for lins in planes:
        R,rk=ideal_basis(lins)
        # complement equations: vectors y with y orthogonal... use nullspace of rows to get annihilator
        Kn,nn=R.nullspace()   # columns span orthogonal complement (w.r.t. dot) of row space
        comps.append((Kn,nn))
    # f in all ideals <=> f orthogonal to all complement vectors
    allc=[]
    for Kn,nn in comps:
        for c in range(nn): allc.append([int(Kn[r,c]) for r in range(len(Md))])
    C=flint.nmod_mat(len(allc),len(Md),P)
    for i,v in enumerate(allc):
        for j,x in enumerate(v): C[i,j]=x
    Fk,fn=C.nullspace()
    coef=[rng.randrange(P) for _ in range(fn)]
    f={}
    for c in range(fn):
        for r in range(len(Md)):
            v=int(Fk[r,c])
            if v: f[Md[r]]=(f.get(Md[r],0)+coef[c]*v)%P
    f={u:v for u,v in f.items() if v}
    # functionals
    phis=[]
    for lins in planes:
        g=solve_in_ideal(f,lins,N,d,rng)
        # basis of the plane: nullspace of the (m+1) x N matrix of lins
        L=flint.nmod_mat(len(lins),N,P)
        for i,l in enumerate(lins):
            for u,v in l.items(): L[i,u.index(1)]=v%P
        Kp,np_=L.nullspace(); assert np_==m+1
        B=[[int(Kp[k,j]) for j in range(m+1)] for k in range(N)]
        gens=[lin_restrict_poly(gi,B,m+1) for gi in g]
        phi=socle_functional(gens,m+1,sigma)
        cache={}
        def ph(w,B=B,phi=phi,cache=cache):
            if w not in cache:
                r=lin_restrict_poly({w:1},B,m+1)
                cache[w]=sum(c*phi.get(u,0) for u,c in r.items())%P
            return cache[w]
        phis.append(ph)
    cs=lam if lam else [rng.randrange(1,P) for _ in phis]
    tau=lambda w: sum(c*p(w) for c,p in zip(cs,phis))%P
    # (I_tau)_t for t = 1..sigma-d
    from test_support_G import kernel_low
    gens_all=[]; dims={}
    for t in range(1,sigma-d+1):
        Kt=kernel_low(tau,N,t,sigma); dims[t]=len(Kt)
        if t==sigma-d or t<=d: gens_all+= [(t,k) for k in Kt]
    # Singular: dim of S/<gens> in degree sigma+1 (also degrees sigma-d..sigma+1)
    names=[f"x({i+1})" for i in range(N)]
    def pstr(p): return "+".join(f"{c}*"+"*".join(f"{names[i]}^{e}" for i,e in enumerate(u) if e) for u,c in p.items()) or "0"
    with open('/tmp/gbank.sing','w') as fh:
        fh.write(f"ring S=32003,(x(1..{N})),dp; option(redSB);\nideal G;\n")
        for t,k in gens_all: fh.write(f"G=G,{pstr(k)};\n")
        fh.write(f"ideal sG=std(G);\n")
        fh.write(f"int i; for(i={sigma-d};i<={sigma+1};i++){{ size(kbase(sG,i)); }}\nquit;\n")
    out=subprocess.run([SING,'-q','/tmp/gbank.sing'],capture_output=True,text=True,timeout=3000).stdout.split()
    hf=list(map(int,out[-(d+2):]))
    Kdims={t:dims[t] for t in dims if 2*t<=d-1}
    return dict(d=d,m=m,sigma=sigma,dims_I=dims,K=Kdims,hf_quot=hf,G=(hf[-1]==0))

def two_planes_meeting(k):
    def spec(N,m,rng):
        # coords: w (k+1), u (m-k), v (m-k), r (k+1)
        e=lambda i:{tuple(1 if j==i else 0 for j in range(N)):1}
        w=list(range(k+1)); u=list(range(k+1,m+1)); v=list(range(m+1,2*m+1-k)); r=list(range(2*m+1-k,N))
        return [[e(i) for i in v+r],[e(i) for i in u+r]]
    return spec
def three_general(N,m,rng):
    e=lambda i:{tuple(1 if j==i else 0 for j in range(N)):1}
    P1=[e(i) for i in range(m+1)]; P2=[e(i) for i in range(m+1,N)]
    P3=[{**{tuple(1 if j==i else 0 for j in range(N)):1}, **{tuple(1 if j==m+1+i else 0 for j in range(N)):rng.randrange(1,P)}} for i in range(m+1)]
    return [P1,P2,P3]
if __name__=='__main__':
    cases=[]
    for (d,m) in [(4,3),(3,5)]:
        for k in range(-1,m):
            cases.append((d,m,f"two planes meeting in P^{k}",two_planes_meeting(k)))
        cases.append((d,m,"three pairwise disjoint planes",three_general))
    res=[]
    for i,(d,m,name,spec) in enumerate(cases):
        try:
            r=run(d,m,spec,100+i); r['case']=name
        except Exception as ex:
            r=dict(d=d,m=m,case=name,error=str(ex))
        print(r); sys.stdout.flush(); res.append(r)
    json.dump(res,open('logs/07_G_bank.json','w'))
