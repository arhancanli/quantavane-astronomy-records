cd .; echo START $(date)
R=https://s3df.slac.stanford.edu/data/rubin/sim-data
curl -s -C - --retry 5 -o data/prelsst_visits.db $R/prelsst/prelsst_20260922_visits.db; ls -l data/prelsst_visits.db
awk '$1>="2026-07-20"' data/nights.txt | while read n; do f=data/visits/$n.parquet; [ -s $f ] && continue; c=$(curl -s -m 60 -o $f.tmp -w '%{http_code}' $R/completed/simonyi/${n%%-*}/$n.parquet); if [ "$c" = 200 ]; then mv $f.tmp $f; else rm -f $f.tmp; echo "$n $c"; fi; sleep 1; done
curl -s -C - --retry 5 -o data/baseline_v5.1.1.db $R/sims_featureScheduler_runs5.1/baseline/baseline_v5.1.1_10yrs.db; ls -l data/baseline_v5.1.1.db
echo RESULT $(ls data/visits | wc -l) night files $(date)
