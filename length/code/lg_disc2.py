import itertools
from fractions import Fraction as Fr
def ser_mul(a,b,n=7):
    out=[Fr(0)]*n
    for i,x in enumerate(a[:n]):
        if x:
            for j,y in enumerate(b[:n-i]): out[i+j]+=x*y
    return out
def ser_inv_lin(c,n=7):   # 1/(1+c s)
    return [Fr((-c)**k) for k in range(n)]
def run(tv):
    pts=list(itertools.product((1,-1),repeat=3))
    deg=Fr(0); Z2=Fr(0)
    for eps in pts:
        x=[Fr(-eps[i]*tv[i]) for i in range(3)]
        tw=[x[i]+x[j] for i in range(3) for j in range(i,3)]
        e=Fr(1)
        for w in tw: e*=w
        H=sum(x)
        deg+=H**6/e
        s=[Fr(1)]+[Fr(0)]*6
        # (1+H s)^14
        p=[Fr(1)]
        for _ in range(14): p=ser_mul(p+[Fr(0)]*(7-len(p)),[Fr(1),H]+[Fr(0)]*5)
        s=p[:7]+[Fr(0)]*(7-len(p[:7]))
        s=ser_mul(s,ser_inv_lin(3*H))
        for w in tw: s=ser_mul(s,ser_inv_lin(w))
        Z2+=s[6]/e
    return deg,Z2
for tv in [(1,3,7),(2,5,11)]:
    deg,Z2=run(tv)
    print("t=",tv," deg=",deg," Z^2=",Z2," disc=3Z^2-deg^2=",3*Z2-deg**2)
