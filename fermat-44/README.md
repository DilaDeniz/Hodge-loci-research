# The Hodge conjecture for the Fermat sixfold of degree 44

Paper: `fermat44.tex`, PDF in `notes/hodge-conjecture-fermat-sixfold-44.pdf`.

X_44^6 is reported in arXiv:2609.27301 as the smallest Fermat hypersurface for which the Hodge conjecture was open. The paper proves it for all Hodge classes of X_44^6, and gives a combinatorial criterion (★) that extends the method to other Fermat hypersurfaces.

Status: the finite computations are certified by the scripts below; the proof is under independent review.

| script | what it certifies | log |
|---|---|---|
| `code/fermat_classify.py` | Hodge characters of Fermat fourfolds and sixfolds not covered by Shioda/Aoki-type decompositions (the 7 open orbits of X_44^6) | `logs/fermat_classify.txt` |
| `code/certify_hc_X44_6.py` | orbit list, Hodge condition, plurigenera of the quotient threefold, spanning tree of the Double-# reductions | `logs/certify_hc_X44_6.txt` |
| `code/certify_proof_note.py` | every finite step of the paper (plurigenera P_1..P_8 = 0 by exact linear algebra, moving curve, join bookkeeping): 8/8 checks | `logs/certify_proof_note.txt` |
| `code/criterion_star_scan.py` | criterion (★) on Fermat fourfolds and sixfolds d ≤ 120, eightfolds d ≤ 60 | `logs/criterion_star_scan.txt` |

Run: `python3 code/<script>.py` (Python 3, standard library only).
