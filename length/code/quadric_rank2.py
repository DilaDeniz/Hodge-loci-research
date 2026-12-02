"""Hypersurfaces of degree d in P^{2m+1} through two m-planes meeting in a P^{m-1} (a rank-2 quadric Q=P1+P2).
f = sum y_i g_i + x0 x1 r.  Checks: generic class a[P1]+b[P2] has h(d) = codim V_Z = c_quad + C(m+1,2);
the quadric class phi_Q lies in span(phi1,phi2) and has h(d) = c_quad."""
import sys, random
from math import comb
from common import *
d=int(sys.argv[1]); m=int(sys.argv[2]); seed=int(sys.argv[3]) if len(sys.argv)>3 else 1
rng=random.Random(seed)
N=2*m+2; X=list(range(m+2)); Y=list(range(m+2,N)); sigma=(d-2)*(m+1)
g=[rpoly(N,d-1,rng) for _ in Y]
r=rpoly(N,d-2,rng,X)
x0x1={tuple(1 if k in (0,1) else 0 for k in range(N)):1}
f=padd(*[pmul({tuple(1 if k==y else 0 for k in range(N)):1},gi) for y,gi in zip(Y,g)], pmul(x0x1,r))
def plane_phi(j):
    keep=[i for i in X if i!=j]
    H=[restrict(gi,keep) for gi in g]+[restrict(pdiff(f,j),keep)]
    phi=socle_functional([{u:c for u,c in h.items() if c} for h in H],len(keep),sigma)
    return lambda w: 0 if (any(w[i] for i in Y) or w[j]) else phi.get(tuple(w[i] for i in keep),0)
p1,p2=plane_phi(0),plane_phi(1)
# quadric cycle Q = V(y, x0 x1): Gorenstein ideal (y, x0x1, r, g_i|Pi)
HQ=[restrict(x0x1,X),restrict(r,X)]+[restrict(gi,X) for gi in g]
phQ=socle_functional([{u:c for u,c in h.items() if c} for h in HQ],len(X),sigma)
pQ=lambda w: 0 if any(w[i] for i in Y) else phQ.get(tuple(w[i] for i in X),0)
a,b=rng.randrange(1,P),rng.randrange(1,P)
hgen=catalecticant_rank(lambda w:(a*p1(w)+b*p2(w))%P,N,d,sigma-d)
hQ=catalecticant_rank(pQ,N,d,sigma-d)
Sx=list(mons(len(X),sigma)); Mv=flint.nmod_mat(3,len(Sx),P)
for k,u in enumerate(Sx):
    w=tuple(list(u)+[0]*m)
    for rr,ph in enumerate((p1,p2,pQ)): Mv[rr,k]=ph(w)
# c_quad = [t^d] [2][e-1][e]^m
import sympy as sp
t=sp.symbols('t'); br=lambda k: sum(t**i for i in range(k))
cq=sp.expand(br(2)*br(d-2)*br(d-1)**m).coeff(t,d)
print(f"d={d} m={m} seed={seed}: h_d(general a[P1]+b[P2])={hgen} [pred c_quad+C(m+1,2)={cq+comb(m+1,2)}]  h_d(Q)={hQ} [c_quad={cq}]  rank span(phi1,phi2,phiQ)={Mv.rank()} [pred 2]")
