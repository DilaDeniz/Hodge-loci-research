# Theorem B range: fake linear strata F_{k0} have codim >= phi(k0) > c_lin ?
# phi(k0) = [C(m+d,m) - C(m-k0+d, m-k0)] + (m+1-k0) C(m+d-1,m) - [2(m+1)^2 - k0^2]
# c_lin  = C(m+d,m) - (m+1)^2 ;  sigma = (d-2)(m+1) ; level = 2*floor(sigma/d)
from math import comb
def C(a,b): return comb(a,b) if 0<=b<=a else 0
def clin(m,d): return C(m+d,m)-(m+1)**2
def phi(m,d,k0): return (C(m+d,m)-C(m-k0+d,m-k0)) + (m+1-k0)*C(m+d-1,m) - (2*(m+1)**2-k0**2)
def ok(m,d):
    return all(phi(m,d,k0) > clin(m,d) for k0 in range(0,m+1))
def gap(m,d):
    return min(phi(m,d,k0)-clin(m,d) for k0 in range(0,m+1))
print("check phi(m+1)=c_lin:", all(phi(m,d,m+1)==clin(m,d) for m in range(1,30) for d in range(3,30)))
fails=[]
for d in range(3,41):
    for m in range(1,61):
        sig=(d-2)*(m+1); lev=2*(sig//d)
        good = ok(m,d) and (sig-1>=d)
        if lev>=4 and not good: fails.append((d,m))
print("level>=4 cases where Theorem B or sigma-1>=d fails:", fails)
# exact region where everything holds, small m
print("\nRegion (d, minimal m with Thm B + sigma-1>=d, and holds for all larger m up to 60):")
for d in range(3,16):
    ms=[m for m in range(1,61) if ok(m,d) and (d-2)*(m+1)-1>=d]
    mmin=min(ms); allabove=all(m in ms for m in range(mmin,61))
    lev4=min(m for m in range(1,61) if 2*(((d-2)*(m+1))//d)>=4)
    dv=min(m for m in range(1,61) if d>=2+6/(2*m))
    print(f"d={d:2d}: holds for m>={mmin} (contiguous={allabove});  level>=4 from m={lev4};  Duque-Villaflor d>=2+6/n from m={dv}")
print("\nSample gaps (min_k0 phi - c_lin):")
for (d,m) in [(3,5),(3,6),(4,3),(5,3),(6,2),(7,2),(4,2),(3,3),(3,4)]:
    print(f"  d={d} m={m}: c_lin={clin(m,d)}, gap={gap(m,d)}, phi list={[phi(m,d,k) for k in range(m+2)]}")
