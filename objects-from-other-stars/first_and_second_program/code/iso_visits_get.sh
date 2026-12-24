cd .
echo START $(date)
grep -o 'nightsum/lsstcam/[0-9/]*' data/sched_index.html | sed 's#nightsum/lsstcam/##; s#/$##; s#/#-#g' | sort -u > data/nights.txt
while read n; do f=data/visits/$n.parquet; [ -s $f ] && continue
 c=$(curl -s -m 60 -o $f.tmp -w '%{http_code}' https://s3df.slac.stanford.edu/data/rubin/sim-data/completed/simonyi/${n%%-*}/$n.parquet); if [ "$c" = 200 ]; then mv $f.tmp $f; else rm -f $f.tmp; echo "$n $c"; fi; sleep 1.5; done < data/nights.txt
echo RESULT files $(ls data/visits | wc -l) of $(wc -l < data/nights.txt) nights $(date)
