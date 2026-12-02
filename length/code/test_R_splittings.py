"""(R) test in level >= 4: hypersurfaces f = sum y_i g_i + F_1...F_r with Pi = V(y) = P^{m+1}.
Components C_j = V(y,F_j) (CI), Gorenstein ideal (F_j, prod_{k!=j}F_k, g_i|Pi) on Pi.
Compare h_tau(d) for a general combination of the [C_j] with codim of the tangent space of the family V."""
import sys, random
import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from common import *
def run(d,m,degs,seed):
    assert sum(degs)==d
    rng=random.Random(seed); N=2*m+2; X=list(range(m+2)); Y=list(range(m+2,N)); sigma=(d-2)*(m+1)
    g=[rpoly(N,d-1,rng) for _ in Y]
    F=[rpoly(N,a,rng,X) for a in degs]
    prodF={tuple([0]*N):1}
    for Fj in F: prodF=pmul(prodF,Fj)
    f=padd(*[pmul({tuple(1 if k==y else 0 for k in range(N)):1},gi) for y,gi in zip(Y,g)], prodF)
    gPi=[restrict(gi,X) for gi in g]
    phis=[]
    for j in range(len(F)):
        other={tuple([0]*N):1}
        for k,Fk in enumerate(F):
            if k!=j: other=pmul(other,Fk)
        gens=[restrict(F[j],X),restrict(other,X)]+gPi
        ph=socle_functional([{u:c for u,c in h.items() if c} for h in gens],len(X),sigma)
        phis.append(ph)
    def mk(c):
        return lambda w: 0 if any(w[i] for i in Y) else sum(cj*ph.get(tuple(w[i] for i in X),0) for cj,ph in zip(c,phis))%P
    # rank of span of component functionals
    Sx=list(mons(len(X),sigma)); Mv=flint.nmod_mat(len(phis),len(Sx),P)
    for r_,ph in enumerate(phis):
        for k,u in enumerate(Sx): Mv[r_,k]=ph.get(u,0)
    span=Mv.rank()
    c=[rng.randrange(1,P) for _ in phis]
    h=catalecticant_rank(mk(c),N,d,sigma-d)
    # tangent space of the family V: (y)_d + J_d + sum_j (prod_{k!=j}F_k) * S_{a_j}(x)
    Sd=list(mons(N,d)); idx={u:k for k,u in enumerate(Sd)}; rows=[]
    for u in Sd:
        if any(u[i] for i in Y): rows.append({u:1})
    J=[pdiff(f,i) for i in range(N)]
    for jj in J:
        for v in range(N):
            rows.append({tuple(a+(1 if k==v else 0) for k,a in enumerate(w)):cc for w,cc in jj.items()})
    for j,a in enumerate(degs):
        other={tuple([0]*N):1}
        for k,Fk in enumerate(F):
            if k!=j: other=pmul(other,Fk)
        for e in mons(len(X),a):
            mono=[0]*N
            for vi,ei in zip(X,e): mono[vi]=ei
            rows.append(pmul(other,{tuple(mono):1}))
    M=flint.nmod_mat(len(rows),len(Sd),P)
    for r_,row in enumerate(rows):
        for w,cc in row.items(): M[r_,idx[w]]=(int(M[r_,idx[w]])+cc)%P
    codimT=len(Sd)-M.rank()
    lev=2*(sigma//d)
    verdict = "R holds (NL = V, reduced)" if h==codimT else f"EXCESS {codimT-h}"
    print(f"d={d} m={m} level={lev} factors={degs}: primitive span={span-1}  codim T(V)={codimT}  h_tau(d) general={h}  -> {verdict}")
    sys.stdout.flush()
if __name__=='__main__':
    cases=[(4,3,[1,1,1,1]),(4,3,[1,2,1]),(5,3,[1,1,1,1,1]),(5,3,[1,1,1,2]),(5,3,[1,2,2]),(5,3,[1,1,3]),
           (6,2,[1,1,1,1,1,1]),(6,2,[2,2,2]),(6,2,[1,2,3]),(6,2,[1,1,2,2])]
    for k,(d,m,degs) in enumerate(cases): run(d,m,degs,100+k)
