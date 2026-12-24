import urllib.request,urllib.parse,time,re
def multi(src,pos,rad=3,out='*',extra=None,h='vizier.cfa.harvard.edu'):
    """pos list of (ra,de); returns header, rows (dicts) with key _1 = input position"""
    body="-source=%s\n-out.add=_1,_r\n-out=%s\n-c.rs=%s\n-out.max=5000\n%s-c=<<====lst\n%s\n====lst\n"%(src,out,rad,''.join(f'{k}={v}\n' for k,v in (extra or {}).items()),'\n'.join('%.6f %+.6f'%p for p in pos))
    t=urllib.request.urlopen(urllib.request.Request(f'https://{h}/viz-bin/asu-tsv',body.encode(),headers={'User-Agent':'python-client','Content-Type':'text/plain'}),timeout=150).read().decode(errors='ignore')
    H=None; R=[]; err=[l for l in t.splitlines() if 'Error' in l][:2]; L=[l for l in t.splitlines()]; i=0
    while i<len(L):
        l=L[i]
        if l and l[0]!='#' and H is None and '\t' in l: H=l.split('\t'); i+=3; continue
        if l.startswith('#') or not l.strip(): 
            if l.startswith('#RESOURCE') or l.startswith('#Table'): H=None
            i+=1; continue
        if H: R.append(dict(zip(H,[c.strip() for c in l.split('\t')])))
        i+=1
    return R,err
if __name__=='__main__':
    P=[(156.37622,14.035387),(161.9830,7.66422),(155.53553,8.69894)]
    for s,o in (('II/328/allwise','AllWISE,W1mag,W2mag,W3mag'),('II/246/out','2MASS,Jmag,Kmag'),('II/349/ps1','objID,gmag,rmag,imag,zmag,ymag'),('II/379','*'),('II/335/galex_ais','*'),('II/365/catwise','*'),('VII/294','*'),('IX/68','*'),('J/A+A/682/A34','*'),('II/371/des_dr2','*'),('II/376','*'),('V/161','*'),('VIII/65/nvss','*'),('J/ApJS/255/30','*'),('II/363/unwise','*')):
        t=time.time()
        try: r,e=multi(s,P,3,o); print(s,len(r),e,str(r[0])[:260] if r else '','%.0f s'%(time.time()-t))
        except Exception as x: print(s,'ERR',repr(x)[:80])
