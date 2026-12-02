"""Cubic 2m-folds through three m-planes in a P^{m+1}: f = sum y_i g_i + x0 x1 x2.
Checks: codim T(T_m) = c_lin + C(m,2);  h_tau(3) = c_lin + min(C(m,2),C(m,3)) for a general class a[P1]+b[P2];
the class of P3 lies in span(phi1,phi2) and has h(3) = c_lin."""
import sys, random
from math import comb
from common import *
m=int(sys.argv[1]); seed=int(sys.argv[2]) if len(sys.argv)>2 else 1
rng=random.Random(seed)
N=2*m+2; X=list(range(m+2)); Y=list(range(m+2,N)); sigma=m+1
g=[rpoly(N,2,rng) for _ in Y]
f=padd(*[pmul({tuple(1 if k==y else 0 for k in range(N)):1},gi) for y,gi in zip(Y,g)],
       {tuple(1 if k in (0,1,2) else 0 for k in range(N)):1})
J=[pdiff(f,i) for i in range(N)]
# tangent space of the family T_m: (y)_3 + J_3 + (x1x2,x0x2,x0x1)*S_1(x)
S3=list(mons(N,3)); idx3={u:k for k,u in enumerate(S3)}
rows=[]
for u in S3:
    if any(u[i] for i in Y): rows.append({u:1})
for j in J:
    for v in range(N):
        rows.append({tuple(a+(1 if k==v else 0) for k,a in enumerate(w)):c for w,c in j.items()})
for (a_,b_) in [(1,2),(0,2),(0,1)]:
    for v in X:
        e=[0]*N; e[a_]+=1; e[b_]+=1; e[v]+=1; rows.append({tuple(e):1})
M=flint.nmod_mat(len(rows),len(S3),P)
for r,row in enumerate(rows):
    for w,c in row.items(): M[r,idx3[w]]=int(M[r,idx3[w]])+c
codimT=len(S3)-M.rank()
# plane functionals
def plane_phi(j):           # P_j = V(y, x_j), j in {0,1,2}
    keep=[i for i in X if i!=j]
    H=[restrict(gi,keep) for gi in g]+[restrict(pdiff(f,j),keep)]
    H=[{u:c for u,c in h.items() if c} for h in H]
    phi=socle_functional(H,len(keep),sigma)
    def val(w):
        if any(w[i] for i in Y) or w[j]: return 0
        return phi.get(tuple(w[i] for i in keep),0)
    return val
phis=[plane_phi(j) for j in (0,1,2)]
a,b=rng.randrange(1,P),rng.randrange(1,P)
gen=lambda w:(a*phis[0](w)+b*phis[1](w))%P
hgen=catalecticant_rank(gen,N,3,sigma-3)
h3=catalecticant_rank(phis[2],N,3,sigma-3)
# span check: functionals on x-monomials of degree sigma
Sx=list(mons(len(X),sigma))
Mv=flint.nmod_mat(3,len(Sx),P)
for r in range(3):
    for k,u in enumerate(Sx):
        w=tuple(list(u)+[0]*m); Mv[r,k]=phis[r](w)
clin=comb(m+3,3)-(m+1)**2
print(f"m={m} seed={seed}: codim T(T_m)={codimT} [pred {clin+comb(m,2)}]  h3(general class)={hgen} [pred {clin+min(comb(m,2),comb(m,3))}]"
      f"  h3(P3)={h3} [c_lin={clin}]  rank span(phi1,phi2,phi3)={Mv.rank()} [pred 2]")
