# multiplicities of Sp(6) irreps in Sym^k(V_14) via Racah-Speiser / Brauer: m_lam = sum_w eps(w) mult(w(lam+rho)-rho)
import itertools
from collections import Counter
W14=[tuple(s) for s in itertools.product((1,-1),repeat=3)]+[tuple(s if i==j else 0 for i in range(3)) for j in range(3) for s in (1,-1)]
def sym(k):
    c=Counter()
    for combo in itertools.combinations_with_replacement(range(14),k):
        w=tuple(sum(W14[i][t] for i in combo) for t in range(3)); c[w]+=1
    return c
weyl=[]
for perm in itertools.permutations(range(3)):
    for signs in itertools.product((1,-1),repeat=3):
        # det of signed permutation
        inv=sum(1 for i in range(3) for j in range(i+1,3) if perm[i]>perm[j])
        eps=(-1)**inv
        for s in signs: eps*=s
        weyl.append((perm,signs,eps))
rho=(3,2,1)
def act(w,v):
    perm,signs,_=w; return tuple(signs[i]*v[perm[i]] for i in range(3))
def mult(c,lam):
    lr=tuple(l+r for l,r in zip(lam,rho)); tot=0
    for w in weyl:
        u=act(w,lr); tot+=w[2]*c.get(tuple(a-r for a,r in zip(u,rho)),0)
    return tot
for k in (2,3):
    c=sym(k)
    print(f"Sym^{k}: dim={sum(c.values())}")
    for lam in [(0,0,0),(1,0,0),(1,1,0),(1,1,1),(2,0,0),(2,1,1),(2,2,2),(3,0,0),(2,1,0),(3,1,0),(3,2,1),(3,3,3),(2,2,0),(1,1,1)]:
        mm=mult(c,lam)
        if mm: print("  ",lam,mm)
