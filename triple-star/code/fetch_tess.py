import json,urllib.request,urllib.parse,sys,os,time,zipfile
U={'User-Agent':'python-client'}
def dl(u,out,to=600):
    if os.path.exists(out) and os.path.getsize(out)>10000: return
    for k in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(u,None,U),timeout=to) as r, open(out+'.part','wb') as f:
                while True:
                    b=r.read(1<<20)
                    if not b: break
                    f.write(b)
            os.rename(out+'.part',out); print('ok',os.path.basename(out),os.path.getsize(out)//1000,'kB',flush=True); return
        except Exception as e: print('retry',os.path.basename(out),repr(e)[:80],flush=True); time.sleep(8*(k+1))
tic,ra,de=sys.argv[1:4]; os.makedirs(f'data/lc_{tic}',exist_ok=True); os.makedirs(f'data/cut_{tic}',exist_ok=True)
only=[int(x) for x in sys.argv[4].split(',')] if len(sys.argv)>4 else None
for s,p,t,ex,a,b,u in json.load(open(f'data/products_{tic}.json')):
    if u and u.endswith('.fits') and 'fast' not in u: dl('https://mast.stsci.edu/api/v0.1/Download/file?uri='+urllib.parse.quote(u),f'data/lc_{tic}/s{s:04d}_{p}_{ex}.fits',120)
S=[int(r['sector']) for r in json.load(open(f'data/cutsectors_{tic}.json'))['results']]
for s in sorted(S,key=lambda s:(s not in (65,101),s)):
    if only and s not in only: continue
    dl(f'https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={ra}&dec={de}&y=15&x=15&units=px&sector={s}',f'data/cut_{tic}/s{s:04d}.zip')
print('FETCH DONE',flush=True)
