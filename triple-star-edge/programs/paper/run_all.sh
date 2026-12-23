#!/bin/sh
# Makes the tables, figures and numbers of the paper again from the files in data/. Needs Python 3 with numpy, scipy and matplotlib.
# Usage: sh programs/paper/run_all.sh          (a few minutes; writes to again/ and leaves the published files alone)
# The long steps are not repeated here: edge_bootstrap.py (about an hour), nbody_fit.py (ten minutes), and the three-body runs:
#   cc -O2 -o t3 programs/second/ck2_t3.c -lm ; ./t3 < data/sA_174.in          cc -O2 -o n3bs programs/first/n3bs.c -lm ; ./n3bs < data/nb/d5.in
cd "$(dirname "$0")/../.." || exit 1
H=$(pwd); P=${PYTHON:-python3}; S="$H/programs/second"; W="$H/again/results"; T="$H/again/tables"; X="$H/again/tex"
mkdir -p "$W" "$T" "$X"; cp data/results/* "$W"/; cp tables/impossible_solutions.csv "$T"/
$P -I programs/first/second.py > "$W/first_step.log"
$P -I programs/second/ck2_strict.py "$S" > "$W/ck2_strict.log" 2>/dev/null
$P -I programs/second/ck2_rvwall.py "$S" > "$W/ck2_rvwall.log" 2>/dev/null
$P -I programs/second/ck2_simread.py data/sim.txt
$P -I programs/paper/tables.py "$S" "$H/" "$W" "$T" > "$W/tables.log" 2>/dev/null
$P -I programs/paper/grid.py "$S" "$W" "$T" > "$W/grid.log" 2>/dev/null
$P -I programs/paper/kepler_rv.py "$S" "$W" > "$W/kepler_rv.log"
$P -I programs/paper/profile.py "$S" "$W" 2>/dev/null
$P -I programs/paper/visible.py "$W/visible.csv" > /dev/null
$P -I programs/paper/post.py "$S" "$W" "$T" > "$W/post.log"
$P -I programs/paper/figs.py "$S" "$W" "$X" > /dev/null 2>&1
$P -I programs/paper/make_numbers.py "$W" "$T" "$H" "$X" > /dev/null
for f in tables/*.csv; do cmp -s "$f" "again/$f" && echo "same: $f" || echo "differs: $f"; done
cmp -s tex/numbers.tex "$X/numbers.tex" && echo "same: all numbers of the paper" || diff tex/numbers.tex "$X/numbers.tex"
$P -I programs/paper/check_numbers.py
