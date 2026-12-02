# Tight points, purity and reduced Hodge loci (24 Nov 2026)

Companion to "Spreading Hodge classes" and "The length of a Hodge class".

- tex/tight.tex: the note (PDF in notes/tight-points.pdf) (Theorem R: tight => NL smooth; purity and joins;
  block purity; Conjecture T for block families; isolated classes; Dwork pencil).
- code/mf_end.py: End^*(Q) of a graded matrix factorization over F_32003 (all degrees, both parities).
- code/blocks_purity.py [seed] [all|small|pfaff|d5]: purity of P_a, D_3, D_4, D_5, Pfaffian, one-variable control.
- code/tensor_check.py: Kunneth check (P_1 ⊠ D_3, P_1^{⊠3}).
- code/dwork_pencil.py: h_tau(6) along the Dwork pencil.
- code/dwork_second_order.py, dwork_next_order.py, dwork_component.py: second-order cone at Fermat.
- logs/01-08: outputs (01_blocks_purity.log stops during the Pfaffian; the Pfaffian runs are in 02;
  01_blocks_purity_seed2.log and 03_D5_seed2.log stop after the windows needed by Serre duality).

Requirements: python3, python-flint (pip install python-flint).
