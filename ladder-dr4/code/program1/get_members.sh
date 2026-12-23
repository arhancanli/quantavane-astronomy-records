#!/bin/zsh
# Hunt & Reffert 2023 members (corrected version) from the CfA VizieR mirror, in magnitude slices, resumable
cd "${WORK:-work}/program1"
B="https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-out.max=unlimited"
[ -s hr_clusters.tsv ] || curl -s -m 300 -A python-client "$B&-source=J/A%2BA/673/A114/clusters&-out=Name,ID,Type,N,RA_ICRS,DE_ICRS,r50,pmRA,pmDE,Plx,dist50,CST,CMDCl50" > hr_clusters.tsv
for r in "<11.5" "13.5..15" "15..15.8" "15.8..16.4" "16.4..17"; do f=hr_mem_${r//</lt}.tsv
 [ -s $f ] && continue
 curl -s -m 900 -A python-client --get "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv" --data-urlencode "-source=J/A+A/673/A114/members" --data-urlencode "-out.max=unlimited" --data-urlencode "-out=Name,ID,GaiaDR3,Prob,Gmag,BPmag,RPmag,Plx" --data-urlencode "Gmag=$r" > $f.part && mv $f.part $f
 sleep 5
done
echo RESULT done $(date)
