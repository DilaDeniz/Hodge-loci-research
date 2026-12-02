"""LG(3,6) in P(V_14), V_14 = primitive 3-vectors in C^6 (omega = e1^e4+e2^e5+e3^e6).
Generates a Singular script: I(Z) = moment-map quadrics q_A(x) = omega_V(A.x, x), A in sp(6);
f = omega_V(L(z).x, x) with L(z) = sum l_k(z) A_k; candidate socle cubics c^i = (x ⌟ L^T Omega L)^i."""
import itertools, random, sys
rng=random.Random(int(sys.argv[1]) if len(sys.argv)>1 else 7)
n=6
pairs=[(0,3),(1,4),(2,5)]
trip=list(itertools.combinations(range(n),3))
def perm_sign(seq):
    s=1; seq=list(seq)
    for i in range(len(seq)):
        for j in range(i+1,len(seq)):
            if seq[i]>seq[j]: s=-s
            elif seq[i]==seq[j]: return 0
    return s
# basis of V_14 as dict triple->coef (on sorted triples)
basis=[]
for choice in itertools.product(*[(p,q) for p,q in pairs]):
    basis.append({tuple(sorted(choice)):1})
for c in range(n):
    others=[pr for pr in pairs if c not in pr]
    (p1,q1),(p2,q2)=others
    # contraction of e_{p q c}: omega(e_p,e_q)=+1 for (p,q) in pairs; element e_{p1 q1 c} - e_{p2 q2 c} (with sort signs)
    v={}
    for (p,q),sg in [((p1,q1),1),((p2,q2),-1)]:
        t=tuple(sorted((p,q,c))); s=perm_sign((p,q,c))
        v[t]=v.get(t,0)+sg*s
    basis.append(v)
assert len(basis)==14
# check primitivity: contraction (omega ⌟ x)_c = sum_{(p,q) in pairs} x_{p q c}
def x_comp(vec,i,j,k):
    s=perm_sign((i,j,k))
    if s==0: return 0
    return s*vec.get(tuple(sorted((i,j,k))),0)
for v in basis:
    for c in range(n):
        assert sum(x_comp(v,p,q,c) for p,q in pairs)==0
# symbolic: x_{ijk} as linear forms in z_1..z_14 : list of (r,coef)
def X(i,j,k):
    s=perm_sign((i,j,k))
    if s==0: return []
    t=tuple(sorted((i,j,k)))
    return [(r,s*b[t]) for r,b in enumerate(basis) if t in b]
def lin(terms): return "+".join(f"({c})*z({r+1})" for r,c in terms) if terms else "0"
Xs={(i,j,k):lin(X(i,j,k)) for i in range(n) for j in range(n) for k in range(n)}
# sp(6) basis
Om=[[0]*6 for _ in range(6)]
for p,q in pairs: Om[p][q]=1; Om[q][p]=-1
spb=[]
def E(i,j): M=[[0]*6 for _ in range(6)]; M[i][j]=1; return M
def add(A,B,s=1): return [[A[i][j]+s*B[i][j] for j in range(6)] for i in range(6)]
for i in range(3):
    for j in range(3):
        spb.append(add(E(i,j),E(j+3,i+3),-1))          # [[a,0],[0,-a^T]]
for i in range(3):
    for j in range(i,3):
        B=E(i,j+3) if i==j else add(E(i,j+3),E(j,i+3))
        spb.append(B)                                   # [[0,b],[0,0]], b sym
        C=E(i+3,j) if i==j else add(E(i+3,j),E(j+3,i))
        spb.append(C)
assert len(spb)==21
def is_sp(A):
    # A^T Om + Om A = 0
    for i in range(6):
        for j in range(6):
            s=sum(A[k][i]*Om[k][j] for k in range(6))+sum(Om[i][k]*A[k][j] for k in range(6))
            if s: return False
    return True
assert all(is_sp(A) for A in spb)
out=[]
out.append('LIB "random.lib"; system("random", 777);')
out.append("ring S=32003,(z(1..14)),dp; option(redSB);")
# x tensor as Singular polys
out.append("poly xx; int i,j,k;")
# define procedure: omega_V(Ax, x) for matrix A with poly entries
# (A.x)_{ijk} = sum_l A_il x_ljk + A_jl x_ilk + A_kl x_ijl ; omega_V(y,x) = sum over complementary sorted triples I,J of sign(I+J) y_I x_J
comp=[(I,tuple(sorted(set(range(6))-set(I)))) for I in trip]
def omegaV_expr(Aname):
    terms=[]
    for I,Jt in comp:
        s=perm_sign(I+Jt)
        i,j,k=I
        ycomp=[]
        for l in range(6):
            ycomp.append(f"{Aname}[{i+1},{l+1}]*({Xs[(l,j,k)]})")
            ycomp.append(f"{Aname}[{j+1},{l+1}]*({Xs[(i,l,k)]})")
            ycomp.append(f"{Aname}[{k+1},{l+1}]*({Xs[(i,j,l)]})")
        terms.append(f"({s})*({'+'.join(ycomp)})*({Xs[Jt]})")
    return "+".join(terms)
out.append("matrix A[6][6]; ideal I;")
for A in spb:
    out.append("A=0;")
    for i in range(6):
        for j in range(6):
            if A[i][j]: out.append(f"A[{i+1},{j+1}]={A[i][j]};")
    out.append(f"I=I,{omegaV_expr('A')};")
out.append("I=simplify(I,2); \"quadrics:\"; size(I); ideal sI=std(I); \"HF C[Z]:\"; for(i=0;i<=4;i++){ size(kbase(sI,i)); }")
# L(z) = sum_k l_k(z) A_k, random linear l_k
out.append("matrix L[6][6]; poly lk;")
for A in spb:
    out.append("lk=sparsepoly(1,1,0,1000);")
    for i in range(6):
        for j in range(6):
            if A[i][j]: out.append(f"L[{i+1},{j+1}]=L[{i+1},{j+1}]+({A[i][j]})*lk;")
out.append(f"poly f={omegaV_expr('L')};")
out.append("\"f in I:\"; reduce(f,sI)==0;")
out.append("ideal Jf=jacob(f); ideal sB=std(I+Jf); \"HF B:\"; intvec hb; for(i=0;i<=8;i++){ hb[i+1]=size(kbase(sB,i)); } hb;")
# socle of B in degree 3: (I+J):m in degree 3 mod (I+J)
out.append("ideal soc=std(quotient(sB,maxideal(1))); ideal soc3=reduce(kbase(soc,3),sB); \"socle dim deg3 (std of quotient, kbase):\"; size(kbase(sB,3))-size(kbase(soc,3));")
# candidate cubics c^c = sum_{a<b} x_{abc} beta_{ab}, beta = L^T Om L
out.append("matrix Om[6][6];")
for i in range(6):
    for j in range(6):
        if Om[i][j]: out.append(f"Om[{i+1},{j+1}]={Om[i][j]};")
out.append("matrix beta=transpose(L)*Om*L;")
out.append("ideal C;")
for c in range(6):
    terms=[f"({Xs[(a,b,c)]})*beta[{a+1},{b+1}]" for a in range(6) for b in range(a+1,6)]
    out.append(f"C=C,{'+'.join(terms)};")
out.append("ideal Cr=reduce(C,sB); \"candidates nonzero in B:\"; size(simplify(Cr,2));")
out.append("int bad=0; for(i=1;i<=6;i++){ for(j=1;j<=14;j++){ if(reduce(Cr[i]*var(j),sB)!=0){bad++;} } } \"candidates killed by all variables (bad count):\"; bad;")
out.append("\"rank of candidates in B_3:\"; size(std(Cr+sB))-size(sB);")
out.append("quit;")
open('lg36_wedge.sing','w').write("\n".join(out))
print("ok")
