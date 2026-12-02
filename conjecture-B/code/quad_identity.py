# Closed forms behind the configuration-free bound beta(k) (fake quadric strata):
#   (i)  sum_{n=3}^{m+2} gamma(n) = c_quad + m(m+2)
#   (ii) beta(k) strictly decreasing in k on [2, m+1]
#   (iii) beta(m) - c_quad = 2 gamma(m+2) - 4m - iota,  beta(m+1) - c_quad = gamma(m+2) - 2m - 1 - iota
from quad_universal import gamma, c_quad, ideal_par
ok=True; cnt=0; exc=[]; low=[]
for d in range(4,41):
    e=d-1
    for m in range(1,61):
        cq=c_quad(m,d); io=ideal_par(m,e)
        G=[0,0]+[gamma(n,e) for n in range(2,m+3)]   # G[n]=gamma(n)
        s=sum(G[3:m+3])
        if s!=cq+m*(m+2): ok=False; print("identity fails",d,m)
        # beta(k) = sum_{i=1}^k G[m+3-i] + (m+2-k) G[m+2] - [2m(m+2) - k(k-2) + iota]
        b=[]; acc=0
        for k in range(1,m+2):
            acc+=G[m+3-k]
            if k>=2: b.append(acc+(m+2-k)*G[m+2]-(2*m*(m+2)-k*(k-2)+io))
        if any(b[i+1]>=b[i] for i in range(len(b)-1)): ok=False; print("not strictly decreasing",d,m)
        if m>=2 and b[-2]-cq != 2*G[m+2]-4*m-io: ok=False; print("beta(m) formula fails",d,m)
        if b[-1]-cq != G[m+2]-2*m-1-io: ok=False; print("beta(m+1) formula fails",d,m)
        lev=2*(((d-2)*(m+1))//d)
        if lev>=4:
            if m>=2 and b[-2]<=cq: low.append((d,m))
            if b[-1]<=cq: exc.append((d,m))
        cnt+=1
print(f"checked {cnt} pairs (4<=d<=40, 1<=m<=60): identities and monotonicity hold = {ok}")
print("level>=4: strata k<=m not separated at:", low)
print("level>=4: top stratum k=m+1 not separated at:", exc)
