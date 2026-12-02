# Cubic second rung: cubics containing three m-planes P1,P2,P3 in a P^{m+1} = Pi
#   f = sum_i y_i g_i + l1 l2 l3,   P_j = V(y, l_j).
# (A) codim of the family by a tangent computation at a random point (any m).
# (B) m=3: classes w_j = det Jac(y, l_j, g, l_k l_l) in R_sigma (Villaflor's formula);
#     relation among w1,w2,w3; Hilbert function of A_tau for tau = a w1 + b w2.
import sys, random, itertools
from math import comb
from flint import nmod_mat
p = 1000003
def monos(n, d):
    if n == 0: return [()] if d == 0 else []
    return [(a,)+r for a in range(d,-1,-1) for r in monos(n-1,d-a)]
def padd(P,Q,c=1):
    R=dict(P)
    for k,v in Q.items():
        R[k]=(R.get(k,0)+c*v)%p
    return {k:v for k,v in R.items() if v}
def pmul(P,Q):
    R={}
    for a,c in P.items():
        for b,c2 in Q.items():
            k=tuple(x+y for x,y in zip(a,b)); R[k]=(R.get(k,0)+c*c2)%p
    return {k:v for k,v in R.items() if v}
def pdiff(P,i):
    R={}
    for a,c in P.items():
        if a[i]:
            b=list(a); b[i]-=1; R[tuple(b)]=(R.get(tuple(b),0)+c*a[i])%p
    return {k:v for k,v in R.items() if v}
def setup(m, seed):
    rnd=random.Random(seed); N=2*m+2; nx=m+2
    def var(i):
        e=[0]*N; e[i]=1; return {tuple(e):1}
    def rlin_x(): 
        P={}
        for i in range(nx): P=padd(P,var(i),rnd.randrange(1,p))
        return P
    def rquad():
        return {mm:rnd.randrange(1,p) for mm in monos(N,2)}
    lam=[rlin_x() for _ in range(3)]
    g=[rquad() for _ in range(m)]
    f=pmul(pmul(lam[0],lam[1]),lam[2])
    for i in range(m): f=padd(f,pmul(var(nx+i),g[i]))
    return N,nx,var,lam,g,f
def rank_rows(rows, idx):
    M=nmod_mat(len(rows),len(idx),[0]*(len(rows)*len(idx)),p)
    for r,P in enumerate(rows):
        for k,v in P.items(): M[r,idx[k]]=v
    return M.rank()
def family_codim(m, seed=5):
    N,nx,var,lam,g,f=setup(m,seed)
    M3=monos(N,3); idx={x:i for i,x in enumerate(M3)}
    rows=[]
    for i in range(m):
        for q in monos(N,2): rows.append(pmul(var(nx+i),{q:1}))
    for (j,k) in [(0,1),(0,2),(1,2)]:
        for i in range(nx): rows.append(pmul(pmul(lam[j],lam[k]),var(i)))
    for i in range(N):
        for j in range(N): rows.append(pmul(var(i),pdiff(f,j)))
    return len(M3)-rank_rows(rows,idx)
def det_poly(Mx):
    n=len(Mx)
    if n==1: return Mx[0][0]
    R={}
    for j in range(n):
        if not Mx[0][j]: continue
        minor=[row[:j]+row[j+1:] for row in Mx[1:]]
        R=padd(R,pmul(Mx[0][j],det_poly(minor)),1 if j%2==0 else p-1)
    return R
def classes(m, seed=5):
    N,nx,var,lam,g,f=setup(m,seed)
    ws=[]
    for j in range(3):
        k,l=[t for t in range(3) if t!=j]
        fs=[var(nx+i) for i in range(m)]+[lam[j]]
        gs=g+[pmul(lam[k],lam[l])]
        Jac=[[pdiff(P,i) for i in range(N)] for P in fs+gs]
        ws.append(det_poly(Jac))
    return N,f,ws
def hilbert_of(N,f,w,ts):
    sig=N//2  # cubic: sigma = m+1
    part=[pdiff(f,i) for i in range(N)]
    out={}
    for t in ts:
        deg=t+sig
        Md=monos(N,deg); idx={x:i for i,x in enumerate(Md)}
        Jrows=[pmul(P,{q:1}) for P in part for q in monos(N,deg-2)]
        rJ=rank_rows(Jrows,idx)
        rows=Jrows+[pmul(w,{q:1}) for q in monos(N,t)]
        out[t]=rank_rows(rows,idx)-rJ
    return out
if __name__=="__main__":
    for m in [2,3,4,5]:
        pred=comb(m+4,3)-(3*m+4)-m*(m+2)
        print(f"(A) m={m}: codim of three-planes family (tangent) = {family_codim(m)}   parameter count = {pred}   c_lin = {comb(m+1,3)}  Lambda(m+2) = {comb(m+1,3)+comb(m-1,2)}", flush=True)
    m=3
    N,f,ws=classes(m)
    sig=m+1
    # relation among w1,w2,w3 modulo J in degree sigma
    Md=monos(N,sig); idx={x:i for i,x in enumerate(Md)}
    part=[pdiff(f,i) for i in range(N)]
    Jrows=[pmul(P,{q:1}) for P in part for q in monos(N,sig-2)]
    rJ=rank_rows(Jrows,idx)
    print(f"(B) m={m}: rank of span(w1,w2,w3) in R_sigma = {rank_rows(Jrows+ws,idx)-rJ} (expect 2)", flush=True)
    for sg in itertools.product([1,p-1],repeat=2):
        comb_=padd(padd(ws[0],ws[1],sg[0]),ws[2],sg[1])
        if rank_rows(Jrows+[comb_],idx)==rJ:
            print("    relation: w1 %s w2 %s w3 = 0 in R" % ('+' if sg[0]==1 else '-', '+' if sg[1]==1 else '-'), flush=True)
    for j in range(3):
        print(f"    h of [P{j+1}]: h(1),h(2),h(3) =", hilbert_of(N,f,ws[j],[1,2,3]), flush=True)
    rnd=random.Random(11)
    for trial in range(3):
        a,b=rnd.randrange(1,p),rnd.randrange(1,p)
        tau=padd({k:(a*v)%p for k,v in ws[0].items()},ws[1],b)
        print(f"    tau = a w1 + b w2 (random a,b): h(1),h(2),h(3) =", hilbert_of(N,f,tau,[1,2,3]), flush=True)
    for (a,b,name) in [(1,1,'w1+w2'),(1,p-1,'w1-w2'),(1,2,'w1+2w2'),(2,1,'2w1+w2')]:
        tau=padd({k:(a*v)%p for k,v in ws[0].items()},ws[1],b)
        print(f"    tau = {name}: h(1),h(2),h(3) =", hilbert_of(N,f,tau,[1,2,3]), flush=True)
