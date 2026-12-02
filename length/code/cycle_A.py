"""Gorenstein algebra A_[Z] of a parametrized cycle Z in a random degree-d hypersurface through Z.
C[Z]_t = span of param monomials of 'multidegree t*w'. f = sum lambda_i q_i, q_i a basis of I(Z)_2.
B = C[Z]/(J_f|_Z), A_t = rank of the catalecticant of the socle functional phi on C[Z]_sigma."""
import sys, random, itertools
import flint
P=16777213
random.seed(int(sys.argv[3]) if len(sys.argv)>3 else 1)
def mons_total(nv, deg):
    if nv==1: yield (deg,); return
    for i in range(deg+1):
        for r in mons_total(nv-1,deg-i): yield (i,)+r
class Param:
    def __init__(self, kind):
        self.kind=kind
        if kind=='veronese':   # P2 -> P5, C[Z]_t = deg 2t in s0,s1,s2
            self.nv=3; self.coords=[(2,0,0),(1,1,0),(1,0,1),(0,2,0),(0,1,1),(0,0,2)]
        elif kind=='p1p1p1':   # P1^3 -> P7, multidegree (t,t,t)
            self.nv=6; self.coords=[tuple([1-a,a,1-b,b,1-c,c]) for a in (0,1) for b in (0,1) for c in (0,1)]
        elif kind.startswith('segre'):   # segre_a_b : P^a x P^b, bidegree (t,t)
            _,A_,B_=kind.split('_'); self.a=int(A_); self.b=int(B_)
            self.nv=self.a+self.b+2
            self.coords=[tuple([1 if k==i else 0 for k in range(self.a+1)]+[1 if k==j else 0 for k in range(self.b+1)]) for i in range(self.a+1) for j in range(self.b+1)]
        self.N=len(self.coords)
    def basis(self,t):
        if self.kind=='veronese': return list(mons_total(3,2*t))
        if self.kind=='p1p1p1':
            out=[]
            for a in range(t+1):
                for b in range(t+1):
                    for c in range(t+1): out.append((t-a,a,t-b,b,t-c,c))
            return out
        if self.kind.startswith('segre'):
            return [u+v for u in mons_total(self.a+1,t) for v in mons_total(self.b+1,t)]
def add(u,v): return tuple(x+y for x,y in zip(u,v))
def run(kind,d):
    Z=Param(kind); N=Z.N; m=(N-2)//2; sigma=(d-2)*(m+1)
    # I(Z)_2 : kernel of S_2(x) -> C[Z]_2
    xm=[(i,j) for i in range(N) for j in range(i,N)]
    B2=Z.basis(2); idx2={u:k for k,u in enumerate(B2)}
    M=flint.nmod_mat(len(xm),len(B2),P)
    for r,(i,j) in enumerate(xm): M[r,idx2[add(Z.coords[i],Z.coords[j])]]+=1
    K,nul=M.transpose().nullspace()   # columns of K: combos of xm in kernel
    quads=[]
    for c in range(nul):
        q={}
        for r in range(len(xm)):
            v=int(K[r,c])
            if v: q[xm[r]]=v
        quads.append(q)
    # dq_i/dx_j restricted: element of C[Z]_1 as dict mono->coef
    def dq(q,j):
        out={}
        for (a,b),v in q.items():
            if a==j and b==j: out[Z.coords[j]]=(out.get(Z.coords[j],0)+2*v)%P
            elif a==j: out[Z.coords[b]]=(out.get(Z.coords[b],0)+v)%P
            elif b==j: out[Z.coords[a]]=(out.get(Z.coords[a],0)+v)%P
        return out
    Bd2=Z.basis(d-2)
    Lam=[{u:random.randrange(P) for u in Bd2} for _ in quads]
    def mul(p1,p2):
        out={}
        for u,a in p1.items():
            for v,b in p2.items():
                w=add(u,v); out[w]=(out.get(w,0)+a*b)%P
        return out
    F=[]
    for j in range(N):
        tot={}
        for L,q in zip(Lam,quads):
            for w,c in mul(L,dq(q,j)).items(): tot[w]=(tot.get(w,0)+c)%P
        F.append({w:c for w,c in tot.items() if c})
    def Jspan(t):
        Bt=Z.basis(t); idx={u:k for k,u in enumerate(Bt)}
        if t<d-1: return Bt,idx,None
        mult=Z.basis(t-(d-1)); rows=len(F)*len(mult)
        M=flint.nmod_mat(rows,len(Bt),P); r=0
        for Fj in F:
            for u in mult:
                for w,c in Fj.items(): M[r,idx[add(w,u)]]=c
                r+=1
        return Bt,idx,M
    hB=[]
    for t in range(sigma+2):
        Bt,idx,M=Jspan(t)
        hB.append(len(Bt)-(M.rank() if M is not None else 0))
    Bs,idxs,Ms=Jspan(sigma)
    Kp,nn=Ms.nullspace()
    assert nn==1, ("B_sigma dim",nn)
    phi={u:int(Kp[idxs[u],0]) for u in Bs}
    hA=[]
    for t in range(sigma+1):
        Bt=Z.basis(t); Bc=Z.basis(sigma-t)
        C=flint.nmod_mat(len(Bt),len(Bc),P)
        for i,u in enumerate(Bt):
            for k,v in enumerate(Bc): C[i,k]=phi[add(u,v)]
        hA.append(C.rank())
    print(f"{kind} d={d} m={m} sigma={sigma}\n  B={hB[:sigma+1]} (B_sigma+1={hB[sigma+1]}) dimB={sum(hB)}\n  A={hA} dimA={sum(hA)}  codim(T NL)=A_d={hA[d]}")
    sys.stdout.flush()
if __name__=='__main__':
    run(sys.argv[1],int(sys.argv[2]))
