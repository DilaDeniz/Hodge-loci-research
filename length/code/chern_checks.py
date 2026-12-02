# [Z]^2 = c_m(N_{Z/X}) and disc = (-1)^m (d Z^2 - (Z.h^m)^2) for several Z
import sympy as sp
a,b,h=sp.symbols('a b h')
def trunc(expr, vars_, degs):
    p=sp.Poly(sp.expand(expr),*vars_)
    out=0
    for mon,c in p.terms():
        if all(e<=D for e,D in zip(mon,degs)): out+=c*sp.prod([v**e for v,e in zip(vars_,mon)])
    return out
def series_inv(expr, vars_, degs, order):
    # 1/expr as truncated power series (expr has constant term 1)
    x=sp.expand(expr-1); s=0; term=1
    for k in range(order+1):
        s+=term; term=trunc(sp.expand(-term*x),vars_,degs)
    return trunc(s,vars_,degs)
def report(name,d,m,cN_num,cN_den,vars_,degs,top_mono,top_val,degZ):
    inv=series_inv(cN_den,vars_,degs,sum(degs)+2)
    c=trunc(sp.expand(cN_num*inv),vars_,degs)
    p=sp.Poly(c,*vars_)
    # c_m = degree-m part; integrate: coefficient of top_mono * top_val
    cm=sum(coef for mon,coef in p.terms() if mon==top_mono)*top_val
    tp=sp.Rational(cm)-sp.Rational(degZ**2,d)
    disc=(-1)**m*d*tp
    print(f"{name:28s} d={d} m={m}  Z^2={cm}  Z^2_prim={tp}  (-1)^m d Z^2_prim={disc}")
    return disc
# Segre P2xP3 in P11, cubic tenfold (m=5): c(N_{Z/X}) = (1+H)^12 / ((1+a)^3 (1+b)^4 (1+3H)), int a^2 b^3 = 1
H=a+b
report("Segre P2xP3, d=3",3,5,(1+H)**12,(1+a)**3*(1+b)**4*(1+3*H),(a,b),(2,3),(2,3),1,10)
# P1 x Q^k, k=4 (m=5,d=3), k=5 (m=6,d=3), k=3 (m=4,d=4): c(T_Q)=(1+b)^(k+2)/(1+2b), int a b^k = 2, deg = (k+1)*2
for k,d in [(4,3),(5,3),(3,4),(2,4),(2,5)]:
    m=k+1; n=2*(k+2)
    report(f"P1xQ{k}, d={d}",d,m,(1+H)**n*(1+2*b),(1+2*a)*(1+b)**(k+2)*(1+d*H),(a,b),(1,k),(1,k),2,(k+1)*2)
# P1xP1xP1 in P7: vars a,b,c ; H=a+b+c ; int abc=1 ; deg 6
c=sp.symbols('c'); H3=a+b+c
for d in [3,4,5,6]:
    report(f"P1xP1xP1, d={d}",d,3,(1+H3)**8,(1+2*a)*(1+2*b)*(1+2*c)*(1+d*H3),(a,b,c),(1,1,1),(1,1,1),1,6)
# Veronese surface in P5: Z=P2, H=2h, int h^2=1, deg 4
for d in [3,6,7,8,9]:
    report(f"Veronese v2(P2), d={d}",d,2,(1+2*h)**6,(1+h)**3*(1+d*2*h),(h,),(2,),(2,),1,4)
# Linear P^m sanity, cubic, m=5
report("P5 linear, d=3",3,5,(1+h)**6,(1+3*h),(h,),(5,),(5,),1,1)
report("Segre P1xP4 in P11, d=3",3,5,(1+H)**12,(1+a)**2*(1+b)**5*(1+3*H),(a,b),(1,4),(1,4),1,5)
# scroll S(1,1,1,2,2) via Theorem 8 closed form
def scroll(d,m):
    return sp.Rational(-((1-d)**(m+1)*((m+2)*d**2-2*(m+1)*d-2)+2), d**3)*(-1)**m*d
print("scroll S_5 d=3:",scroll(3,5), " S(1,2,2) d=4:",scroll(4,3), " S(2,2) d=4:",scroll(4,2))
