#!/usr/bin/env bash
# Reproduce every computation reported in NOTE.pdf.  Usage:  ./run_all.sh [quick|full]
#   quick (~15 min on 2 cores): everything except the three n = 8 independent checks
#   full  (~2 h):               also the n = 8 independent checks, the n = 8 residue cross-check and the n = 8 formula
# Logs go to results/<name>.log ; a FAILED line is printed if a script exits with an error.
MODE=${1:-quick}
cd "$(dirname "$0")/code"
R=../results; mkdir -p $R
P1=2147483647; P2=1000000009
run () { name=$1; shift; echo "[$(date +%H:%M:%S)] $name: $*"; { time "$@" ; } > $R/$name.log 2>&1 || echo "   FAILED: $name"; }

# 0. first-order engines (reproduce Movasati Table 1 / Prop. 21, the AG normalisation constant, Kloosterman Thm 1.3)
run 00_validate_locus_fermat   python3 validate_locus.py
run 01_calibrate_ag_81         python3 calibrate_ag.py
run 02_generic_point_firstorder python3 generic_point.py 0
run 03_root_cause_A_lambda     python3 root_cause.py
# 1. node analysis + ker(i_*) = 0 (defect of the 15-nodal hyperplane section)
run 10_nodes_seed0             python3 nodes.py 0
run 11_min_support             python3 min_support.py 0
run 12_defect_gram             python3 defect_check.py
# 2. Fermat Taylor-series method (floating point)
for a in "0 3 generic" "0 5 generic" "1 4 generic" "2 4 generic" "0 4 split" "1 4 split"; do
  set -- $a; run 20_series_${3}_s$1_M$2 python3 series_run.py $1 $2 $3; done
run 21_validate_series_vs_AG   python3 validate_series.py 0 3
run 22_II_taylor_coeffs        python3 main_II.py 0 5 0.01
run 23_kappa_generic_s0        python3 kappa.py generic 0 5 0.01
run 24_kappa_generic_s1        python3 kappa.py generic 1 4 0.005
run 25_kappa_generic_s2        python3 kappa.py generic 2 4 0.005
run 26_kappa_split_s0          python3 kappa.py split 0 4 0.005
run 27_kappa_split_s1          python3 kappa.py split 1 4 0.005
run 28_direct_real_eps         python3 direct_check.py
# 3. Fermat Taylor-series method, EXACT mod p
run 30_exact_kappa_p1_s0       python3 exact_kappa.py $P1 0 4 generic
run 31_exact_kappa_p2_s1       python3 exact_kappa.py $P2 1 4 generic
run 32_exact_kappa_M6          python3 exact_kappa.py $P1 3 6 generic
for m in q_only cone m_split m_mix m_mix_rank2; do run 33_exact_kappa_mode_$m python3 exact_kappa.py $P1 4 5 $m; done
for s in 3 4 5; do run 34_exact_kappa_detM_s$s python3 exact_kappa.py $P1 $s 4 m_mix; done
run 40_exact_obstr_n6          python3 exact_obstruction.py 6 $P1 0 4 generic 1,-1,2,1/2,-3
run 41_exact_obstr_n6_split    python3 exact_obstruction.py 6 $P1 0 4 split 1,-1,2
for a2 in 112 122 222 121; do export A2=$a2; run 42_exact_obstr_n6_pair$a2 python3 exact_obstruction.py 6 $P2 7 4 generic 1,-1,2,5/3; done; unset A2
run 43_exact_obstr_n8_s0       python3 exact_obstruction.py 8 $P1 0 3 generic 1,-1,2,1/2
run 44_exact_obstr_n8_s1       python3 exact_obstruction.py 8 $P2 1 3 generic 1,-1,3/2
run 45_exact_obstr_n8_split    python3 exact_obstruction.py 8 $P1 0 3 split 1,-1,2
# 4. INDEPENDENT method at random integer cubic sixfolds (no Fermat point, no series)
for s in 0 1 2 3 4 5 6 7 8; do run 50_indep_n6_generic_s$s python3 independent_check.py $s generic; done
for s in 1 2 3 4; do run 51_indep_n6_degM_s$s python3 independent_check.py $s degM; done
for s in 0 1 2 3 4 5 6 7 8 9 10 11 12; do run 52_exact_indep_p1_s$s python3 exact_independent.py $P1 $s; done
for s in 13 14 15; do run 53_exact_indep_p2_s$s python3 exact_independent.py $P2 $s; done
for s in 1 2 3 4 5 6; do run 54_exact_indep_degM_s$s python3 exact_independent.py $P2 $s degM; done
# 5. randomized identity test of kappa = -det(M)/4 (coefficients uniform in F_p)
for s in $(seq 101 110); do run 55_identity_p1_s$s python3 exact_identity_test.py $P1 $s; done
for s in $(seq 201 210); do run 56_identity_p2_s$s python3 exact_identity_test.py $P2 $s; done
if [ "$MODE" = "full" ]; then
  # 7. n = 8 explicit formula: data at 10 random cubic eightfolds, block fit, covariant fit, out-of-sample prediction
  run 70_n8_law_s0 python3 n8_law.py 0
  echo "[$(date +%H:%M:%S)] 71_n8_law_more: n8_law.py seeds 1..9"
  ( for s in 1 2 3 4 5 6 7 8 9; do python3 n8_law.py $s | sed "s/^/[seed $s] /"; done ) > $R/71_n8_law_more.log 2>&1
  run 72_n8_fit_block python3 n8_fit.py
  run 73_n8_fit_covariants python3 n8_fit2.py
  run 74_n8_predict python3 n8_predict.py
  run 60_validate_n8_vs_AG       python3 validate_n8.py
  for s in 0 1 2; do run 61_indep_n8_s$s python3 independent_check_n8.py $s; done
fi
if [ "$MODE" = "full" ]; then
  # 8-9. version 1.2: Theorem E identity test, geometry at D, lattices and explicit threefolds (about 1.5 h)
  for s in 501 502 503; do run 75_n8_identity_p1_s$s python3 exact_n8_identity.py $P1 $s; done
  for s in 601 602 603; do run 75_n8_identity_p2_s$s python3 exact_n8_identity.py $P2 $s; done
  run 80_d_analysis_s1 python3 d_analysis.py 1
  run 81_lattice_dp python3 lattice_dp.py
  run 82_scroll_D python3 scroll_D.py
  for s in 0 1 2; do run 83_flag_locus_s$s python3 flag_locus.py $s; done
  for z in flag scroll122 scroll113 v5 p1p1p1; do run 84_zlocus_$z python3 zlocus.py $z 1; done
  for m in -1 0 1; do run 85_configuration_m$m python3 disjoint_planes.py $m 3; done
  for s in 11 12; do run 86_rank_at_D_s$s python3 rank_at_D.py $s; done
  for md in W scroll glue; do run 87_glue_locus_$md python3 glue_locus.py $md 1 4; done
  for w in generic D Dcone; do run 88_degen_v5type_$w python3 degen_test.py v5type $w 1 4; done
  for w in generic Dcone; do run 89_degen_flagtype_$w python3 degen_test.py flagtype $w 2 4; done
fi
if [ "$MODE" = "full" ]; then
  # 10. version 1.3: Carlson-Griffiths intersection numbers, flag degeneration into split cubics, split points of V_Z
  bash ./gen_v13_logs.sh
  # 11. version 1.4: lattice table of threefolds, Enriques-Fano threefolds (lambda = -2, 2)
  bash ./gen_v14_logs.sh
  # 12. version 1.5: exact rational certificates and the node localisation of Theorem C
  bash ./gen_v15_logs.sh
  # 13. version 1.6: localisation proof for n = 8, normality of the projected flag threefold
  bash ./gen_v16_logs.sh
  # 14. version 1.7: the vanishing locus of the eightfold obstruction
  bash ./gen_v17_logs.sh
  # 15. version 1.8: geometric input of the algebraicity theorem
  bash ./gen_v18_logs.sh
  echo "--- version 1.9: Theorem P (planes of a 3-plane), obstructions of every order, Eckardt cones, arcs in H_lambda, Segre fourfold"
  bash ./gen_v19_logs.sh
  echo "--- version 2.0: sums of cubic norms (two determinants, block rule)"
  bash ./gen_v20_logs.sh
  echo "--- version 2.6: Hassett cones, quartic fourfolds, arc of order 10"
  bash ./gen_v26_logs.sh
  echo "--- version 3.5: complete intersections in Gr(2,n), the abelian/non-abelian bridge"
  bash ./gen_v35_logs.sh
  echo "--- version 3.6: scrolls in every degree, primitive families of degree d, scroll joins, Fermat"
  bash ./gen_v36_logs.sh
  echo "--- version 3.7: Gr(k,n), natural normalisation of lambda_*"
  bash ./gen_v37_logs.sh
fi
echo "done. Summaries: grep -h -E 'EQUAL|DIFFERENT|nonzero obstruction|κ =|II / ' $R/*.log"
