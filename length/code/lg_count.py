# codim of cubic 12-folds containing LG(3,6) in P^13: h^0(O(3)) - 14^2 + dim(sp6 + scalars)
from fractions import Fraction; from itertools import combinations
def dimC3(l):
    rho=(3,2,1); roots=[]
    for i,j in combinations(range(3),2):
        for s in (-1,1):
            e=[0]*3; e[i]=1; e[j]=s; roots.append(e)
    for i in range(3):
        e=[0]*3; e[i]=2; roots.append(e)
    r=Fraction(1)
    for a in roots: r*=Fraction(sum((x+y)*z for x,y,z in zip(l,rho,a)),sum(y*z for y,z in zip(rho,a)))
    return r
h3=dimC3((3,3,3)); print("h0(O_LG(1),(2),(3)) =",dimC3((1,1,1)),dimC3((2,2,2)),h3,"  codim V_Z =",h3-196+22)
