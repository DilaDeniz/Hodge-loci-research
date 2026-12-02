# Cubic second rung at the tangent level: at the Fermat cubic 2m-fold (m=5, N=12), the complex class
# omega = (x1+x2+x3) * prod_{i=1..4} (x_{2i+2}+x_{2i+3}) * x12  in R = C[x]/(x_i^2) (squarefree),
# a join of a (1,3,1) piece, four L pieces and a point piece. Expect h(1)=7=m+2, h(3)=26=Lambda(m+2).
import itertools
from flint import nmod_mat
p=1000003; N=12; sig=6
def mul(P,Q):
    R={}
    for a,c in P.items():
        for b,c2 in Q.items():
            if a & b: continue
            R[a|b]=(R.get(a|b,0)+c*c2)%p
    return R
def lin(idx): return {1<<i:1 for i in idx}
omega=lin([0,1,2])
for i in range(4): omega=mul(omega,lin([3+2*i,4+2*i]))
omega=mul(omega,lin([11]))
assert all(bin(k).count('1')==sig for k in omega)
def h(t):
    src=[sum(1<<i for i in c) for c in itertools.combinations(range(N),t)]
    tgt=[sum(1<<i for i in c) for c in itertools.combinations(range(N),t+sig)]
    tid={x:j for j,x in enumerate(tgt)}
    rows=[]
    for s in src:
        r=[0]*len(tgt)
        for k,v in mul({s:1},omega).items(): r[tid[k]]=v
        rows.append(r)
    return nmod_mat(len(rows),len(tgt),[x for rr in rows for x in rr],p).rank() if tgt else 0
print("Hilbert function of A_omega:", [h(t) for t in range(0,sig+1)])
print("expected (1+3t+t^2)(1+t)^4 = [1, 7, 19, 26, 19, 7, 1]")
