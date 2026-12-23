"""disk test, second measure: raw OGLE-IV disk curves of the fast list, season shifts with the second program's functions (imported, unchanged)"""
import sys,json,os,time; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from second_timing import *
B=D+'out/'; ty={}; 
for l in open(D+'data/gd/ident.dat'): ty[l[:19].strip()]=l[20:24].strip()
cat={}
for fn in ('ecl.dat','ell.dat'):
    for l in open(D+'data/gd/'+fn):
        try: cat[l[:19].strip()]=(float(l[20:27]),l[62:68].strip(),l[68:74].strip())
        except ValueError: pass
L=json.load(open(B+'diskfast.json')); o=B+'disk_raw.jsonl'; done={json.loads(l)['id'] for l in open(o)} if os.path.exists(o) else set(); print('START',len(L),time.ctime(),flush=True); n=0
with open(o,'a') as g:
    for i,P,r0,er0,sc0 in L:
        if i in done: continue
        a=fetch('gd',4,i); d=dict(id=i,P=P,ty=ty.get(i,'?'),I=cat.get(i,(None,))[0],r1=r0,er1=er0)
        try:
            tm=np.average(a[:,0]); f1=lambda t: 1/P*(1-r0/YR*(t-tm)); F=full(a,f1(tm-1500),tm-1500,f1(tm+1500),tm+1500,K=6,it=4,minpt=15)
            if F:
                x=F['ts']-F['tm']; N=F['f']*x+.5*F['c']*x*x+F['d3']*x**3/6-F['sh']; y=x/YR; e=F['e']; k=e<.03
                if k.sum()>=5: b,C,ch=wls(np.vander(y[k],3,increasing=True),N[k],e[k]); s=np.sqrt(max(1,ch/(k.sum()-3))); f0=b[1]; d.update(r=float(-2*b[2]/f0),er=float(2*np.sqrt(C[2,2])*s/f0),scat=float(np.std(N[k]-np.vander(y[k],3,increasing=True)@b)),ns=int(k.sum()),n=len(a))
        except Exception as ex: d['err']=str(ex)[:80]
        g.write(json.dumps(d,default=float)+chr(10)); g.flush(); n+=1; time.sleep(.15)
print('RESULT',n,time.ctime(),flush=True)
