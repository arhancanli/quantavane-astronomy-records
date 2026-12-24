"""usage: midbh_c2_mock.py fake | mock KIND N"""
import sys,os,time; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from midbh_c2_fit import *
OUT=os.path.dirname(os.path.abspath(__file__))+'/../out/'
Ms=np.array([1.5e4,2e4,2.5e4,3e4,3.6e4,4.5e4,6e4,1e5]); As=np.array([1e-3,.01,.015,.02,.03,.045,.1,.25]); CL=[(68,21.5)]
KIND=dict(point=(3e4,1e-3,'plummer'),p45=(4.5e4,1e-3,'plummer'),s03=(3.5e4,.03,'plummer'),s10=(5.5e4,.1,'plummer'),jaffe=(6e4,.2,'jaffe'))
def stat(L,T):
    m=L.max(); P=2*(m-L[0]); a=P.min(0); mm=P.min(1); la=np.log(As); g=np.linspace(la[0],la[-1],600); pa=np.interp(g,la,a); a99=np.exp(g[pa<5.41].max()); lm=np.log(Ms); h=np.linspace(lm[0],lm[-1],600); pm=np.interp(h,lm,mm); ok=pm<6.63
    return dict(M=Ms[mm.argmin()],a=As[a.argmin()],a99=a99,Mlo=np.exp(h[ok].min()),Mhi=np.exp(h[ok].max()),big=a[As>=.1].min(),point=a[0],none=2*(m-T),Tc=2*(L[0][:,As<=.1].max()-max(L[0][:,As>=.2].max(),T)))
def report(nm,L,T): s=stat(L,T); print(nm,' '.join('%s %.3g'%(k,v) for k,v in s.items()),flush=True); return s
if __name__=='__main__':
    t0=time.time(); cen=cgrid(-1.2,1.2,-1.2,1.2,.3)
    if sys.argv[1]=='fake':
        out=[]
        for rad,n in ((25,7),(45,14),(65,20)):
            for j in range(n):
                t=2*np.pi*(j+.5)/n; d=real(los='',x0=rad*np.cos(t),y0=rad*np.sin(t),cen=cen); L=scan(d,Ms,As,'plummer',CL,it=50)[0]; T=scan(d,[1.],[1e-3],'plummer',CL,it=50)[0].max(); s=report('FAKE %d_%d n %d'%(rad,j,d.n),L,T); out.append((s['Tc'],s['none']))
        d=real(los='',cen=cen); s=report('TRUE',scan(d,Ms,As,'plummer',CL,it=50)[0],scan(d,[1.],[1e-3],'plummer',CL,it=50)[0].max()); o=np.array(out); np.save(OUT+'fake.npy',o); print('RESULT fake %d done: Tc max %.1f true %.1f ; any dark body max %.1f true %.1f ; %.0f s'%(len(o),o[:,0].max(),s['Tc'],o[:,1].max(),s['none'],time.time()-t0))
    else:
        kind,N=sys.argv[2],int(sys.argv[3]); M,a,sh=KIND[kind]; rng=np.random.default_rng(100+len(kind)+int(M)); d0=real(los='',cen=cen); cl=Cluster(68.,21.5); T,Nn=tables(cl,M,a,sh); wt=np.r_[1,np.full(len(EB)-1,.5)]; Td=(smear(T)@wt)/(Nn@wt)[None,:,None]; res=[]
        phf=lambda r: cl.phi(r)+dark(r,M,a,sh)
        for q in range(N):
            c=rng.normal(0,.5,2).clip(-.9,.9); R=np.hypot(d0.x-c[0],d0.y-c[1]).clip(RG[0],RG[-1]*.99); ir=np.abs(np.log(R)[:,None]-np.log(RG)).argmin(1); p=(1-qf)*Td[d0.ic,ir]*2.5+0; p=np.c_[p,qf-p.sum(1)*0]; cs=np.cumsum(p,1); cs/=cs[:,-1:]; iv=(cs<rng.random(d0.n)[:,None]).sum(1); v=np.where(iv<len(VG),VG[np.minimum(iv,len(VG)-1)]+(rng.random(d0.n)-.5)*2.5,75+rng.random(d0.n)*200)
            los=[]; f=np.where((v>64)&(np.hypot(d0.x,d0.y)<2.5)&(iv<len(VG)))[0][:5]
            for i,ez in zip(f,(35.,8.,16.,8.,4.)):
                r=np.hypot(R[i]*PC,ZG); ph=phf(r); vz=np.arange(0,260,2.); E=ph[:,None]+v[i]**2/2+vz**2/2; den=np.where(E<0,.5*cl.f0,np.where(E<cl.Et,np.exp(-np.maximum(E,0)/cl.s2)-np.exp(-cl.W0),0))*WZ[:,None]; pv=den.sum(0); 
                if pv.sum()<=0: continue
                los.append((i,rng.choice(vz,p=pv/pv.sum())*rng.choice([-1,1])+rng.normal()*ez,ez))
            d=Data(d0.x,d0.y,v,dd.e[np.zeros(1,int)]*0+EC[d0.ic],cen,1.,bgd,los); L=scan(d,Ms,As,'plummer',CL,it=50)[0]; T0=scan(d,[1.],[1e-3],'plummer',CL,it=50)[0].max(); s=report('MOCK %s %d nfast %d nlos %d'%(kind,q,((v>75)&(d0.R[0]<3)).sum(),len(los)),L,T0); res.append([s[k] for k in s])
        res=np.array(res); k=list(s); np.save(OUT+'mock_%s.npy'%kind,res); g=lambda n: res[:,k.index(n)]
        print('RESULT mock %s N %d: M in 99%% range %d ; true a <= a99 %d ; a99 median %.3f (16-84 %.3f-%.3f) ; M best median %.3g ; cost of a>=0.1 median %.1f min %.1f ; cost of point median %.1f ; %.0f s'%(kind,N,((g('Mlo')<=M)&(g('Mhi')>=M)).sum(),(g('a99')>=a*.999).sum(),np.median(g('a99')),*np.percentile(g('a99'),[16,84]),np.median(g('M')),np.median(g('big')),g('big').min(),np.median(g('point')),time.time()-t0))
