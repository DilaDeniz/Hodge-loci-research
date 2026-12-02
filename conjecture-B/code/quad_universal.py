# Conjecture B_1, configuration-free bound for the fake quadric strata with k = dim(K'∩W) <= m+1.
# rank rho = m exactly => dim K' = m+2;  (q,a) CI => c_e = gamma(m+2) fixed.
# Chain bound: codim Phi(<v1..vk>) >= sum_{i=1}^k gamma(m+3-i),
#   gamma(n) = h_{C[n vars]/(CI deg 2, e-1)}(e).
# params: Gr(m+2,2m+2) = m(m+2); ideals (q,a): full dim; K': (m+2)m - k(k-2).
from math import comb
def C(a,b): return comb(a,b) if 0<=b<=a else 0
def pmul(A,B):
    R=[0]*(len(A)+len(B)-1)
    for i,x in enumerate(A):
        if x:
            for j,y in enumerate(B): R[i+j]+=x*y
    return R
def q(k): return [1]*k
def gamma(n,e):
    P=pmul(q(2),q(e-1))   # numerator for CI(2,e-1); free part (1-t)^-(n-2)
    return sum(P[j]*C(e-j+n-3,n-3) for j in range(len(P)) if j<=e) if n>=3 else (P[e] if e<len(P) else 0)
def c_quad(m,d):
    e=d-1; H=pmul(q(2),q(e-1))
    for _ in range(m): H=pmul(H,q(e))
    return H[d]
def ideal_par(m,e):
    n=m+2
    if e-1==2: return 2*(C(n+1,2)-2)
    return (C(n+1,2)-1)+(C(n+e-2,e-1)-C(n+e-4,e-3)-1)
def univ_bound(m,d,k):
    e=d-1
    phi=sum(gamma(m+3-i,e) for i in range(1,k+1))
    trans=(m+2-k)*gamma(m+2,e)
    params=m*(m+2)+ideal_par(m,e)+(m+2)*m-k*(k-2)
    return phi+trans-params
if __name__=="__main__":
    bad=[]; rows=[]
    for d in range(4,41):
        for m in range(1,61):
            sig=(d-2)*(m+1)
            if 2*(sig//d)<4: continue
            cq=c_quad(m,d)
            worst=min(univ_bound(m,d,k) for k in range(2,m+2))
            if worst<=cq: bad.append((d,m,worst,cq))
            if m<=5 and d<=8: rows.append((d,m,cq,[univ_bound(m,d,k) for k in range(2,m+2)]))
    print("level>=4, d>=4 (d<=40, m<=60): cases where universal bound <= c_quad:", bad[:30], " total:", len(bad))
    for r in rows: print(f"d={r[0]} m={r[1]} c_quad={r[2]} universal bounds k=2..m+1: {r[3]}")
