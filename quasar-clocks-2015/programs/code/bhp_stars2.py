"""C4 diagnosis and C4b. For each star: (1) period error of the catalogue; (2) sine fitted to Gaia DR4 G only (2014.6-2020.05) and carried forward to ZTF r after MJD 58868."""
import sys,json,numpy as np; sys.path.insert(0,'code'); import bhp_new as nw
S=json.load(open('data/targets.json')); M=json.load(open('data/miras_sel.json')); L=[]
def sine(t,y,P,tm): x=2*np.pi*(t-tm)/P; H=np.c_[np.ones(len(t)),-np.cos(x),-np.sin(x)]; p=np.linalg.lstsq(H,y,rcond=None)[0]; return ((y-H@p)**2).sum(),np.arctan2(p[2],p[1])/(2*np.pi),np.hypot(p[1],p[2]),1-((y-H@p)**2).sum()/((y-y.mean())**2).sum()
def raw(gid):
    g=json.load(open(f'data/lc/{gid}.json'))['G']; t,f,e=(np.array(x,float) for x in g); q=(f>0)&(e/f<.1); return t[q]+55197.,-2.5*np.log10(f[q])
for i,m in enumerate(M):
    s=S.get('M%02d'%i)
    try: tg,yg=raw(s['gid']); d=nw.load(None,s['oid'],'Z'); t,y=d[0],d[1]; q=t>58868; t,y=t[q],y[q]; assert len(t)>=12 and len(tg)>=15
    except Exception as e: continue
    Ps=m['P']*np.linspace(.92,1.08,321); c=[sine(tg,yg,P,tg.mean())[0] for P in Ps]; P=Ps[int(np.argmin(c))]; _,o,A,ex=sine(tg,yg,P,tg.mean()); tm=tg.mean()+o*P; dz=[sine(t,y,x,t.mean())[0] for x in Ps]; Pz=Ps[int(np.argmin(dz))]
    _,off,Az,ez=sine(t,y,P,tm); E=m['E']-2400000.5 if m['E']>2400000 else m['E']; cat=sine(t,y,m['P'],E)[1]; pred=((t.mean()-E)*(1/m['P']-1/P)); catg=sine(tg,yg,m['P'],E)[1]
    L.append((off,ex,ez,cat,catg)); print('M%02d P cat %.1f Gaia %.1f ZTF %.1f | Gaia explained %.2f | ZTF phase off from the Gaia prediction %+.3f (ZTF explained %.2f, n %d) | catalogue phase off: in Gaia %+.2f, in ZTF %+.2f'%(i,m['P'],P,Pz,ex,off,ez,len(t),catg,cat))
a=np.array(L); g=a[:,1]>.5; print('RESULT C4b: %d stars, within 0.15 cycle: %d, median %.3f; of those with a clear Gaia sine (explained > 0.5): %d of %d'%(len(a),(abs(a[:,0])<.15).sum(),np.median(a[:,0]),(abs(a[g,0])<.15).sum(),g.sum()))
