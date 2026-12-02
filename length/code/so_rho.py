import flint
from so_parse import parse_poly, poly_str, P
lines=open('so_b4b5.txt').read().strip().split('\n')
n4,n5=map(int,lines[0].split())
b4=[parse_poly(l) for l in lines[1:1+n4]]; b5=[parse_poly(l) for l in lines[1+n4:1+n4+n5]]
b5idx={next(iter(p)):k for k,p in enumerate(b5)}
M=flint.nmod_mat(n4,14*n5,P)
for l in open('so_b4mult.txt'):
    head,poly=l.split(':',1); i,j=map(int,head.split())
    for e,c in parse_poly(poly).items():
        M[i-1,(j-1)*n5+b5idx[e]]=c
K,nk=M.transpose().nullspace()
print("socle dim in degree 4:",nk)
rho={}
for a in range(n4):
    c=int(K[a,0])
    if c:
        (e,v),=b4[a].items()
        rho[e]=(rho.get(e,0)+c*v)%P
open('so_rho.sing','w').write("poly rho="+poly_str(rho)+";\n")
print("rho terms:",len(rho))
