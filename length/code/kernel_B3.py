import flint
P=32003
rows=open('cat_B3B4.txt').read().split('\n')
n3,n4=map(int,rows[0].split())
M=flint.nmod_mat(n3,n4,P)
for i in range(n3):
    v=list(map(int,rows[1+i].split()))
    for j,x in enumerate(v): M[i,j]=x%P
r=M.rank(); print("catalecticant B3 x B4 rank =",r,"of",n3,"x",n4)
K,nul=M.transpose().nullspace()   # left kernel: vectors c with c^T M = 0
print("left kernel dim (extra tangent directions of NL in B_3) =",nul)
Kr,nr=M.nullspace(); print("right kernel dim (in B_4) =",nr)
mons=[l.strip() for l in open('b3_monomials.txt') if l.strip()]
import json
ker=[[int(K[i,c]) for i in range(n3)] for c in range(nul)]
json.dump({'mons':mons,'ker':ker},open('kernel_B3.json','w'))
for c in range(nul):
    supp=[(mons[i],ker[c][i]) for i in range(n3) if ker[c][i]]
    print(f"e_{c+1}: {len(supp)} monomials, e.g.", supp[:6])
