import random, itertools, flint
P=16777213
def mons(nv,deg):
    if nv==0:
        if deg==0: yield ()
        return
    if nv==1: yield (deg,); return
    for i in range(deg,-1,-1):
        for r in mons(nv-1,deg-i): yield (i,)+r
def rpoly(nv,deg,rng,vars_=None):
    """random form of degree deg in variables vars_ (indices) of an nv-variable ring"""
    vars_=list(range(nv)) if vars_ is None else vars_
    out={}
    for m in mons(len(vars_),deg):
        e=[0]*nv
        for v,k in zip(vars_,m): e[v]=k
        out[tuple(e)]=rng.randrange(1,P)
    return out
def pmul(a,b):
    out={}
    for u,x in a.items():
        for v,y in b.items():
            w=tuple(i+j for i,j in zip(u,v)); out[w]=(out.get(w,0)+x*y)%P
    return out
def padd(*ps):
    out={}
    for p in ps:
        for u,x in p.items(): out[u]=(out.get(u,0)+x)%P
    return {u:x for u,x in out.items() if x}
def pdiff(a,i):
    out={}
    for u,x in a.items():
        if u[i]:
            w=list(u); w[i]-=1; out[tuple(w)]=(out.get(tuple(w),0)+x*u[i])%P
    return out
def restrict(p,keep):
    """set all variables not in keep to zero; return poly in the kept variables (tuple order = keep)"""
    out={}
    for u,x in p.items():
        if all(u[i]==0 for i in range(len(u)) if i not in keep):
            w=tuple(u[i] for i in keep); out[w]=(out.get(w,0)+x)%P
    return out
def socle_functional(gens,nv,sigma):
    """unique functional on C[t]_sigma killing (gens)_sigma ; returns dict mono->value"""
    B=list(mons(nv,sigma)); idx={u:k for k,u in enumerate(B)}
    rows=[]
    for g in gens:
        dg=sum(next(iter(g)))
        for u in mons(nv,sigma-dg):
            rows.append({tuple(a+b for a,b in zip(w,u)):c for w,c in g.items()})
    M=flint.nmod_mat(len(rows),len(B),P)
    for r,row in enumerate(rows):
        for w,c in row.items(): M[r,idx[w]]=c
    K,n=M.nullspace()
    assert n==1, ("socle dim",n)
    return {u:int(K[idx[u],0]) for u in B}
def catalecticant_rank(phi_of, N, a, b):
    """rank of S_a x S_b -> C, (u,v) -> phi_of(u*v)"""
    A=list(mons(N,a)); Bm=list(mons(N,b))
    M=flint.nmod_mat(len(A),len(Bm),P)
    for i,u in enumerate(A):
        for j,v in enumerate(Bm):
            val=phi_of(tuple(x+y for x,y in zip(u,v)))
            if val: M[i,j]=val
    return M.rank()
