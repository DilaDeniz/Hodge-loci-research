"""(1) Complete intersection cycles: (-1)^m (d Z^2 - (Z.h^m)^2) = prod a_i (d-a_i), checked against Chern classes.
(2) beta(m) - c_quad >= 2C(m+3,3) - 8m - 5 (m>=3) and d^2+2d-25 (m=2), with iota <= C(m+3,2)-2+E_{d-2}."""
import sympy as sp, random, itertools
from math import comb
h=sp.symbols('h')
def ci_disc(d,a):
    m=len(a)-1
    num=sp.prod([1+ai*h for ai in a]); ser=sp.series(num/(1+d*h),h,0,m+1).removeO()
    Z2=sp.prod(a)*sp.expand(ser).coeff(h,m)   # int_Z h^m = deg Z = prod a_i
    return (-1)**m*(d*Z2-sp.prod(a)**2)
bad=0; n=0
for d in range(3,9):
    for m in range(1,6):
        for a in itertools.combinations_with_replacement(range(1,d),m+1):
            n+=1
            if ci_disc(d,a)!=sp.prod([ai*(d-ai) for ai in a]): bad+=1
print(f"CI identity: {n} cases (3<=d<=8, 1<=m<=5, all degree tuples), failures={bad}")
def E(m,j):  # dim (S/q)_j, q quadric in m+2 vars
    return (comb(m+j,m) if j>=0 else 0)+(comb(m+j-1,m) if j>=1 else 0)
def gamma(n,e): return comb(n+e-1,e)-(comb(n+e-3,e-2) if e>=2 else 0)-n
def beta(k,d,m):
    e=d-1; iota=comb(m+3,2)-2+E(m,d-2)
    return sum(gamma(m+3-i,e) for i in range(1,k+1))+(m+2-k)*gamma(m+2,e)-2*m*(m+2)+k*(k-2)-iota
def conv(p,q,top):
    out=[0]*(top+1)
    for i,a in enumerate(p):
        if i>top: break
        for j,b in enumerate(q):
            if i+j>top: break
            out[i+j]+=a*b
    return out
def cquad(d,m):
    s=conv([1,1],[1]*(d-2),d)
    for _ in range(m): s=conv(s,[1]*(d-1),d)
    return s[d]
viol=0; cnt=0; mono=0
for d in range(4,25):
    for m in range(2,25):
        if (d-2)*(m+1) < 2*d: continue          # level >= 4 only
        cnt+=1
        cq=cquad(d,m); bm=beta(m,d,m)-cq
        bound = 2*comb(m+3,3)-8*m-5 if m>=3 else d*d+2*d-25
        if not (bm>=bound>0): viol+=1; print("violation",d,m,bm,bound)
        if any(beta(k,d,m)<=beta(k+1,d,m) for k in range(2,m)): mono+=1
print(f"beta closed form: {cnt} level>=4 cases (4<=d<=24, 2<=m<=24): violations={viol}; beta strictly decreasing in k: failures={mono}")
