#!/bin/zsh
cd "$(dirname "$0")/../data/hitran"
for i in 7 1 45 76 70 59 60 64 65 42 73 74 79 80 81 21 26 114 84 90 91 78 92 93 95 131; do
 [ -s iso$i.par ] || { curl -s -m 280 -A python-client -o iso$i.par -w "$i %{http_code} %{size_download} " "https://hitran.org/lbl/api?iso_ids_list=$i&numin=820&numax=2030"; head -1 iso$i.par | cut -c1-40; sleep 4; }
done
curl -s -m 280 -A python-client -o ch4_nir.par -w "ch4n %{http_code} %{size_download}\n" "https://hitran.org/lbl/api?iso_ids_list=32&numin=1900&numax=3750"; sleep 4
curl -s -m 280 -A python-client -o co2_nir.par -w "co2n %{http_code} %{size_download}\n" "https://hitran.org/lbl/api?iso_ids_list=7,8&numin=1900&numax=3750"; sleep 4
curl -s -m 280 -A python-client -o h2o_nir.par -w "h2on %{http_code} %{size_download}\n" "https://hitran.org/lbl/api?iso_ids_list=1&numin=1900&numax=3750"
echo RESULT done
