#!/bin/sh
# Reproduce logs 01-12 for the Conjecture B rungs section. (11 takes about 5 minutes.)
cd "$(dirname "$0")"
python3 strata_range.py          > ../logs/01_strata_range.log
python3 strata_tangent.py        > ../logs/02_strata_tangent.log
python3 ladder.py                > ../logs/03_ladder.log
python3 ladder_check_families.py > ../logs/04_ladder_families.log
python3 split_random_test.py     > ../logs/05_split_random.log
python3 quad_strata.py           > ../logs/06_quad_strata.log
python3 normal_form_check.py     > ../logs/07_normal_form_check.log
python3 quad_universal.py        > ../logs/08_quad_universal.log
python3 quad_identity.py         > ../logs/09_quad_identity.log
python3 cubic_131.py             > ../logs/10_cubic_131.log
python3 cubic_three_planes.py    > ../logs/11_cubic_three_planes.log
python3 quad_strata_extra.py     > ../logs/12_quad_strata_extra.log
