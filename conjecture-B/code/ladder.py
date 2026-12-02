# Lex/order-ideal ladder at EGH points.
# A' = C[x_1..x_N]/(x_i^e), e=d-1, N=2m+2, sigma=(m+1)(e-1).
# For an AG quotient A of S with I ⊇ (regular seq of degree e) satisfying EGH:
#   h_A = h of a lex ideal L in A'; O = complement (final lex segments, order ideal).
#   O_sigma = {beta0} (lex-smallest), O_{sigma-1} = k smallest monomials (k = h(1) by symmetry).
#   => h(d) >= Lambda(k) := | U_{u in O_sigma ∪ O_{sigma-1}} div_d(u) |.
import itertools, sys
from math import comb
def monos_bounded(N, deg, cap):
    # all exponent vectors of length N, sum=deg, each <= cap, in DEcreasing lex order (largest first)
    out=[]
    def rec(i, rem, cur):
        if i==N-1:
            if rem<=cap: out.append(tuple(cur+[rem]))
            return
        for a in range(min(cap,rem), -1, -1):
            rec(i+1, rem-a, cur+[a])
    rec(0,deg,[])
    return out  # lex-decreasing: first coordinate largest first
def divisors_deg(u, d):
    res=set()
    def rec(i, rem, cur):
        if i==len(u):
            if rem==0: res.add(tuple(cur))
            return
        for a in range(min(u[i],rem),-1,-1):
            rec(i+1, rem-a, cur+[a])
    rec(0,d,[])
    return res
def Lambda(m, d, k):
    N=2*m+2; e=d-1; sig=(m+1)*(e-1)
    top = monos_bounded(N, sig-1, e-1)   # lex-decreasing
    smallest = top[::-1][:k]
    beta0 = monos_bounded(N, sig, e-1)[-1]
    D=set(divisors_deg(beta0,d))
    for u in smallest: D |= divisors_deg(u,d)
    return len(D)
def poly_mul(a,b):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): r[i+j]+=x*y
    return r
def qint(n): return [1]*n
def clin(m,d): return comb(m+d,m)-(m+1)**2
if __name__=="__main__":
    # 1) ladder values
    for (m,d) in [(5,3),(6,3),(3,4),(4,4),(3,5),(2,6),(2,7)]:
        N=2*m+2
        L=[(k,Lambda(m,d,k)) for k in range(m+1, min(N, m+6)+1)]
        print(f"d={d} m={m}: c_lin={clin(m,d)}; Lambda(k) for k=m+1..: {L}", flush=True)
    # 2) rung-1 value c_quad = c_lin + [t^{d-1}] [d-1]^m [d-3]
    print()
    for (m,d) in [(3,4),(4,4),(3,5),(2,6),(2,7),(3,6)]:
        p=[1]
        for _ in range(m): p=poly_mul(p,qint(d-1))
        p=poly_mul(p,qint(d-3))
        cq = clin(m,d) + (p[d-1] if d-1 < len(p) else 0)
        print(f"d={d} m={m}: c_quad (formula) = {cq}, Lambda(m+2) = {Lambda(m,d,m+2)}", flush=True)
