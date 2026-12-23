"""Fetches the public input files into analysis/data/gh and checks them. python get_data.py   (about 100 MB; nothing else in this package needs the network)"""
import os,hashlib,urllib.request,urllib.parse,json
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); L=json.load(open(os.path.join(ROOT,'analysis','data','input_files.json')))
for f in L:
    p=os.path.join(ROOT,'analysis','data','gh',f['file']); os.makedirs(os.path.dirname(p),exist_ok=True)
    if not os.path.exists(p):
        u='https://raw.githubusercontent.com/%s/%s/%s'%(f['repository'],f['commit'],urllib.parse.quote(f['path'])); print('fetch',f['file'],flush=True); b=urllib.request.urlopen(u,timeout=300).read(); open(p,'wb').write(b)
    h=hashlib.sha256(open(p,'rb').read()).hexdigest(); print('ok ' if h==f['sha256'] else 'DIFFERENT',f['file'])
