# Check known families (tensor products of block algebras) against the ladder h(d) >= Lambda(h(1)).
from ladder import Lambda, poly_mul, qint, clin
from itertools import combinations_with_replacement
from functools import reduce
cubic_blocks = {'L':([1,1],1,2), 'D':([1,4,1],2,4), 'P':([1,6,6,1],3,6), 'C':([1,10,28,28,10,1],5,10)}
def coef(p,i): return p[i] if 0<=i<len(p) else 0
print("== cubic 2m-folds: block families (partitions of m+1 into 1,2,3,5) ==")
for m in [5,6,7]:
    d=3; rows=[]
    def parts(n, maxp):
        if n==0: yield []; return
        for p_ in [5,3,2,1]:
            if p_<=n and p_<=maxp:
                for r in parts(n-p_, p_): yield [p_]+r
    name={1:'L',2:'D',3:'P',5:'C'}
    for pt in parts(m+1,5):
        H=reduce(poly_mul,[cubic_blocks[name[q]][0] for q in pt],[1])
        h1, hd = coef(H,1), coef(H,d)
        lam = Lambda(m,d,h1)
        rows.append((hd, ''.join(name[q] for q in pt), h1, lam))
    for hd,nm,h1,lam in sorted(rows):
        print(f"  m={m} {nm:8s} h(1)={h1:3d}  codim={hd:4d}  Lambda(h(1))={lam:4d}  {'OK' if hd>=lam else 'VIOLATION'}{'  (equality)' if hd==lam else ''}")
print("\n== degree d: joins of binary pieces P_a (sums of binary forms), h=[a][d-a] ==")
for (m,d) in [(3,4),(4,4),(3,5),(2,6),(2,7),(3,6)]:
    rows=[]
    for combo in combinations_with_replacement(range(1,d//2+1), m+1):
        H=reduce(poly_mul,[poly_mul(qint(a),qint(d-a)) for a in combo],[1])
        h1,hd=coef(H,1),coef(H,d)
        lam=Lambda(m,d,h1)
        rows.append((hd,combo,h1,lam))
    for hd,combo,h1,lam in sorted(rows)[:8]:
        print(f"  d={d} m={m} a={combo} h(1)={h1} codim={hd} Lambda={lam} {'OK' if hd>=lam else 'VIOLATION'}{'  (equality)' if hd==lam else ''}")
