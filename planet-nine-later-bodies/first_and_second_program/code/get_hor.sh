#!/bin/zsh
# JPL Horizons, documented API, one request at a time: barycentric ecliptic elements on the discovery half-month
mkdir -p data/hor; while read d jd; do f="data/hor/$d.txt"; [[ -s $f ]] && continue
curl -s -S -m 60 -A 'planetnine-clustering-check/0.1 (non-commercial research script)' -G 'https://ssd.jpl.nasa.gov/api/horizons.api' --data-urlencode "format=text" --data-urlencode "COMMAND='DES=${d/_/ };'" --data-urlencode "OBJ_DATA='NO'" --data-urlencode "MAKE_EPHEM='YES'" --data-urlencode "EPHEM_TYPE='ELEMENTS'" --data-urlencode "CENTER='@0'" --data-urlencode "TLIST='$jd'" --data-urlencode "REF_PLANE='ECLIPTIC'" --data-urlencode "OUT_UNITS='AU-D'" --data-urlencode "CSV_FORMAT='YES'" -o $f; sleep 1.5; done < data/hor_list.txt
