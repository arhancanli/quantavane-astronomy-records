import json,urllib.request,time
M=json.load(open('asas/cone.json')); U='https://asassn-v3.ifa.hawaii.edu/v3/stars/%d/lc?format=csv&exclude_quality=0x617'
for n,c in M.items():
    r=json.loads(c)['rows']
    for x in r[:1]:
        try: b=urllib.request.urlopen(urllib.request.Request(U%x['star_id'],headers={'User-Agent':'python-client'}),timeout=90).read(); open(f'asas/{n}.csv','wb').write(b); print(n,x['star_id'],x['mag'],len(b),b.count(b'\n'),flush=True)
        except Exception as e: print(n,'ERR',repr(e)[:100])
        time.sleep(2)
print('neighbours J195819',[(x['sep_arcsec'],x['mag'],x['n_epochs_g']) for x in json.loads(M['J195819'])['rows']])
