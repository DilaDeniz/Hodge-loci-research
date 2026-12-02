"""Second-order obstruction II(lambda) for two split k-planes on a double cover of P^(2k) branched in degree 2e.
usage: python3 dc_obstr.py e k c seed      (same output as ci_obstr.py)"""
import sys
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import ci_obstr as O
from dc_planes import TwoPlanesDC

class _Wrap(TwoPlanesDC):
    def __init__(self, degs, k, c, seed=1):
        super().__init__(degs[0], k, c, seed)

if __name__ == "__main__":
    e, k, c, seed = (int(t) for t in sys.argv[1:5])
    O.TwoPlanesCI = _Wrap
    print(f"[double cover of P^{2*k} branched in degree {2*e}; 'degs' below is (e,)]")
    O.run([e], k, c, seed)
