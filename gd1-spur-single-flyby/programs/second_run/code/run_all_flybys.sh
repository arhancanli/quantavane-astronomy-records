#!/bin/zsh
# eight runs, one after the other; stops after the first failure
cd "$(dirname $0)/.."
echo START $(date)
for s in 1 2 3 4; do for g in log19 modern; do
 nice -n 10 python code/fam2.py $g $s 400000 240000 > data/fam2_${g}_$s.log 2>&1 || { echo STOP $g $s failed; exit 1; }
 tail -1 data/fam2_${g}_$s.log
done; done
echo RESULT all eight done $(date)
