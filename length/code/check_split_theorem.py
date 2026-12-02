"""Split-configuration theorem: checks.
f = sum y_i g_i + F_1...F_r on P^{2m+1}, Pi = V(y) = P^{m+1}, tau = sum c_j [V(y,F_j)]_prim, c generic.
Star algebra A = C[x]/(I_star + gbar), I_star = (F/F_j)_j, HS(A) = n(t)(1-t^{d-1})^m/(1-t)^{m+2},
n(t) = 1 - sum t^{d-a_j} + (r-1) t^d.
(1) codim of the family = h_A(d)  (compare with logs 03/04)
(2) level 2: excess >= h_A(d) - h_A(sigma-d)  (compare with log 04)
(3) every merging step of the induction: x H : C'_{a'} -> C'_d injective, C' = C[x]/(gbar, F_k, F_{k+1}...F_r),
    H = F_1...F_{k-1}, a' = a_k+...+a_r  (random forms mod P)."""
import sys, random
import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from common import *

def polymul(a,b):
    out=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): out[i+j]+=x*y
    return out
def hA(d,m,degs,T):
    r=len(degs); n=[0]*(d+1); n[0]+=1
    for a in degs: n[d-a]-=1
    n[d]+=r-1
    num=n
    for _ in range(m): num=polymul(num,[1]+[0]*(d-2)+[-1])
    # divide by (1-t)^{m+2}: multiply by series sum C(k+m+1,m+1) t^k
    from math import comb
    return [sum(num[i]*comb(t-i+m+1,m+1) for i in range(min(t,len(num)-1)+1)) for t in range(T+1)]

def span_rank(polys,basis_idx):
    if not polys: return 0
    M=flint.nmod_mat(len(polys),len(basis_idx),P)
    for r_,p in enumerate(polys):
        for u,c in p.items(): M[r_,basis_idx[u]]=c
    return M.rank()
def ideal_deg(gens,nv,t):
    out=[]
    for g in gens:
        dg=sum(next(iter(g)))
        if dg<=t:
            for e in mons(nv,t-dg): out.append(pmul(g,{e:1}))
    return out
def merge_step_injective(d,m,degs,k,rng):
    nv=m+2
    gb=[rpoly(nv,d-1,rng) for _ in range(m)]
    F=[rpoly(nv,a,rng) for a in degs]
    T={tuple([0]*nv):1}
    for Fj in F[k:]: T=pmul(T,Fj)
    H={tuple([0]*nv):1}
    for Fj in F[:k-1]: H=pmul(H,Fj)
    gens=gb+[F[k-1],T]
    ap=sum(degs[k-1:])
    Sd=list(mons(nv,d)); idx={u:i for i,u in enumerate(Sd)}
    Id=ideal_deg(gens,nv,d); rI=span_rank(Id,idx)
    Sa=list(mons(nv,ap)); idxa={u:i for i,u in enumerate(Sa)}
    dimCa=len(Sa)-span_rank(ideal_deg(gens,nv,ap),idxa)
    HS=[pmul(H,{e:1}) for e in Sa]
    rk=span_rank(Id+HS,idx)-rI
    return rk==dimCa, dimCa, rk

if __name__=="__main__":
    logged={ (4,3,(1,1,1,1)):(38,38),(4,3,(1,2,1)):(32,32),(5,3,(1,1,1,1,1)):(90,90),(5,3,(1,1,1,2)):(84,84),
     (5,3,(1,2,2)):(78,78),(5,3,(1,1,3)):(68,68),(6,2,(1,1,1,1,1,1)):(57,57),(6,2,(2,2,2)):(48,48),
     (6,2,(1,2,3)):(44,44),(6,2,(1,1,2,2)):(51,51),
     (3,3,(1,1,1)):(7,5),(3,4,(1,1,1)):(16,14),(4,2,(1,1,1,1)):(14,10),(4,2,(1,2,1)):(11,9),
     (5,2,(1,1,1,1,1)):(32,28),(5,2,(1,2,2)):(26,24)}
    rng=random.Random(7)
    ok=True
    for (d,m,degs),(codim,h) in logged.items():
        sigma=(d-2)*(m+1); lev=2*(sigma//d); s=sigma-d
        H=hA(d,m,degs,sigma)
        assert H[sigma]==len(degs)-1, (d,m,degs,H)
        line=f"d={d} m={m} level={lev} a={list(degs)}: h_A(d)={H[d]} (log {codim})"
        ok&= H[d]==codim
        if lev==2:
            lb=H[d]-H[s]; line+=f"  level-2 bound h_A(d)-h_A(s)={lb} (log excess {codim-h})"; ok&= lb==codim-h
        else:
            steps=[merge_step_injective(d,m,list(degs),k,rng) for k in range(2,len(degs))]
            line+="  merge steps x H injective: "+" ".join(f"{dc}->{rk}{'ok' if b else 'FAIL'}" for b,dc,rk in steps)
            ok&= all(b for b,_,_ in steps)
        print(line); sys.stdout.flush()
    print("ALL CONSISTENT" if ok else "MISMATCH")
