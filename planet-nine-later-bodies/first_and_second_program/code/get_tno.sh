#!/bin/zsh
# one documented JPL query: every object with a > 30 AU and q > 25 AU
curl -s -S -m 110 -A 'planetnine-clustering-check/0.1 (non-commercial research script)' -G 'https://ssd-api.jpl.nasa.gov/sbdb_query.api' \
 --data-urlencode 'fields=spkid,full_name,pdes,name,epoch,e,a,q,i,om,w,ma,tp,sigma_a,sigma_e,sigma_q,sigma_i,sigma_om,sigma_w,sigma_ma,condition_code,data_arc,n_obs_used,first_obs,last_obs,H,class,producer,soln_date,source' \
 --data-urlencode 'sb-cdata={"AND":["a|GT|30","q|GT|25"]}' --data-urlencode 'full-prec=1' -o $1
