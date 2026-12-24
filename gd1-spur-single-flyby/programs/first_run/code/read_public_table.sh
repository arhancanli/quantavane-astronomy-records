#!/bin/zsh
# TPW25 DR3 table (259 MB) read as a stream; kept: strip -62<phi1<-12, |phi2|<5, colour cut, error < 0.6; motions stay in the file, the forecast script does not read them inside the spur box
cd "$(dirname $0)/../data"
echo START $(date)
curl -sL -A research-script https://zenodo.org/records/15428120/files/gd1_tbl_with_memb_prob.mrt | awk 'NR>43 && length($0)>540 {n++; p1=substr($0,267,24)+0; p2=substr($0,292,24)+0; if (substr($0,558,1)=="1" && p1>-62 && p1<-12 && p2>-5 && p2<5) {k++; print substr($0,1,19), p1, p2, substr($0,202,21)+0, substr($0,224,21)+0, substr($0,317,20)+0, substr($0,338,24)+0, substr($0,363,21)+0, substr($0,385,21)+0, substr($0,560,23)+0}} END{print "RESULT rows",n,"kept",k > "/dev/stderr"}' > tpw_strip.txt
echo END $(date); wc -l tpw_strip.txt
