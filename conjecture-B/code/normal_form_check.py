# Check Theorem (linear normal form)(iii): for random f in L_{k0}, the restricted partials (d_i f)|_W
# span exactly m+1 forms and C[x]/(them) has Hilbert function [e]^{m+1} (so (y)+J_f is Gorenstein, socle sigma).
import random
from math import comb
from flint import nmod_mat
p=1000003
def monos(n,d):
    if n==0: return [()] if d==0 else []
    return [(a,)+r for a in range(d,-1,-1) for r in monos(n-1,d-a)]
def check(m,d,k0,seed=7):
    rnd=random.Random(seed); N=2*m+2; e=d-1; a=m+1-k0
    xpp=range(a,m+1); yJ=range(m+1,m+1+a)
    def allowed(mm):
        yd=sum(mm[i] for i in range(m+1,N))
        if yd==0: return all(mm[i]==0 for i in xpp)
        if yd==1: return all(mm[i]==0 for i in yJ)
        return True
    f={mm:rnd.randrange(1,p) for mm in monos(N,d) if allowed(mm)}
    # restricted partials to W={y=0}: polynomials in x_0..x_m of degree e
    Me=monos(m+1,e); ide={x:i for i,x in enumerate(Me)}
    parts=[]
    for i in range(N):
        v=[0]*len(Me)
        for mm,c in f.items():
            if mm[i]==0: continue
            nm=list(mm); nm[i]-=1
            if any(nm[j] for j in range(m+1,N)): continue
            v[ide[tuple(nm[:m+1])]]=(v[ide[tuple(nm[:m+1])]]+c*mm[i])%p
        parts.append(v)
    span=nmod_mat(N,len(Me),[x for r in parts for x in r],p).rank()
    # Hilbert function of C[x_0..x_m]/(partials) in each degree t
    hf=[]
    for t in range(0,(m+1)*(e-1)+2):
        Mt=monos(m+1,t); idt={x:i for i,x in enumerate(Mt)}
        rows=[]
        if t>=e:
            for g in parts:
                for mon in monos(m+1,t-e):
                    v=[0]*len(Mt)
                    for j,c in enumerate(g):
                        if c==0: continue
                        z=tuple(x+y for x,y in zip(Me[j],mon)); v[idt[z]]=(v[idt[z]]+c)%p
                    rows.append(v)
        r=nmod_mat(len(rows),len(Mt),[x for rr in rows for x in rr],p).rank() if rows else 0
        hf.append(len(Mt)-r)
    # expected [e]^{m+1}
    ex=[1]
    for _ in range(m+1):
        new=[0]*(len(ex)+e-1)
        for i,x in enumerate(ex):
            for j in range(e): new[i+j]+=x
        ex=new
    ex=ex+[0]
    return span, hf, ex[:len(hf)]
for (m,d) in [(3,4),(5,3),(2,6)]:
    for k0 in range(0,m+2):
        span,hf,ex=check(m,d,k0)
        print(f"m={m} d={d} k0={k0}: span of restricted partials = {span} (expect {m+1}); Hilbert fn == [e]^(m+1): {hf==ex}; h(d)={hf[d]}")
