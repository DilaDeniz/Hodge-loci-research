import sys; sys.path.insert(0,'.')
from test_R_splittings import run
for k,(d,m,degs) in enumerate([(3,3,[1,1,1]),(3,4,[1,1,1]),(4,2,[1,1,1,1]),(4,2,[1,2,1]),(5,2,[1,1,1,1,1]),(5,2,[1,2,2])]):
    run(d,m,degs,200+k)
