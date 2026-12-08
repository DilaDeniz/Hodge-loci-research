# hodge-loci-research

Hodge loci of smooth hypersurfaces: notes, code and logs.

Zeynep Dila Deniz · Independent researcher

| folder | content |
|---|---|
| `notes/` | All papers as PDF. Start with `summary.pdf` (two pages); main note `hodge-loci-two-linear-subspaces-v3.7.pdf`; Fermat X_44^6: `hodge-conjecture-fermat-sixfold-44.pdf`. |
| `two-planes/` | Code, logs and source of the main note (v3.7): Hodge loci in every degree and dimension; two linear subspaces, blocks, joins, scrolls. Movasati's conjecture for cubic sixfolds and eightfolds. Code and logs. |
| `conjecture-B/` | Conjecture B, first rungs: linear cycles conjecture on a dense open set containing the Fermat hypersurface; codimension ladder. |
| `length/` | The length of a Hodge class; degenerate Hodge classes; LG(3,6) on cubic 12-folds. |
| `lg36/` | Certificate for LG(3,6) ⊂ cubic 12-fold: h_τ(3) = 150 vs 156 at an explicit integer cubic. |
| `tight-points/` | Tight points, purity and reduced Hodge loci (Theorem R). |
| `fermat-44/` | The Hodge conjecture for the Fermat sixfold of degree 44 (smallest open Fermat case): paper source, certification scripts and logs. |
| `rechecks/` | Fresh re-runs: exact certificate for sixfolds, eightfold and quartic obstructions. |

Proofs are partly computer-assisted (exact arithmetic, modulo large primes where stated). Each folder has its own README with the commands that reproduce its logs. Requirements: Python 3 with python-flint and sympy; Singular for `.sing` files (set `SINGULAR` to its path).

Computations, code and drafting were carried out with the assistance of an AI agent under the direction of the author.
