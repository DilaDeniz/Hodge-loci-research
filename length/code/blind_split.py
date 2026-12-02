import sys; sys.path.insert(0,'.')
from check_split_theorem import hA
from test_R_splittings import run
cases=[(7,2,[1,1,1,1,1,1,1]),(7,2,[1,1,2,3]),(6,2,[1,1,1,1,2]),(4,4,[1,1,1,1]),(8,2,[1,1,2,4])]
for k,(d,m,degs) in enumerate(cases):
    print(f"prediction d={d} m={m} a={degs}: codim = h_A(d) = {hA(d,m,degs,d)[d]}, excess 0"); sys.stdout.flush()
    run(d,m,degs,500+k)
