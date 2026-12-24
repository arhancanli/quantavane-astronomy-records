"""SECOND PROGRAM, own code, shares nothing with rocky_lc/rocky_joint but the 30 s series and the table of templates.
Colour of the light lost: ratio channel/white inside the transit (between 2nd and 3rd contact) against a straight line through the ratio outside, for e and for b. No Gaussian process, no limb-darkening model:
the pattern common to e and b (star, limb darkening) is removed by the paired difference e - b*(De/Db). Error: bootstrap over visits."""
import numpy as np,glob,sys,json
AG=[l.split() for l in open('data/agol/dbf1.txt')]; AG=[(int(float(a[0])),float(a[2])-.5+50000) for a in AG if len(a)==6 and a[0] in('1.0','2.0','3.0','4.0','5.0','6.0','7.0') and a[1].replace('.','').isdigit()]   # MJD-type days
DUR={1:36.06,2:42.03,3:48.87,4:55.76,5:62.85,6:68.24,7:76.16}; ING={1:3.1,4:4.1}; EDG=np.linspace(1.65,5.15,36); fb=(.07079/.08590)**2
def series(v):
    a=[np.load(f) for f in sorted(glob.glob('data/lc/jw%s001_*.npz'%v))]; t=np.hstack([x['t'] for x in a]); HA=np.hstack([x['F'][:,-1] for x in a]); F=np.vstack([x['F']*x['N'] for x in a]); o=t.argsort(); return t[o],F[o],a[0]['ed'],HA[o]
SH={}
def colour(v,pl):
    t,F,ed,HA=series(v); mid=[c for p,c in AG if p==pl and t[0]<c<t[-1]]
    if not mid: return None
    mid=mid[0]; oth=[(c,DUR[p]) for p,c in AG if abs(c-mid)>1e-4 and t[0]-.06<c<t[-1]+.06]; ha=np.convolve(HA/np.median(HA)-1,np.ones(5)/5,'same'); m=(t-mid)*1440; h=DUR[pl]/2
    # own mid-time: v1 used the forecast times, which are 1 to 5 minutes late for e; here a trapezoid is shifted over the white light and the best shift taken
    W=np.log(F[:,(np.append(ed[:-1],9)>=1.65-1e-6)&(np.append(ed[:-1],9)<5.15-1e-6)].sum(1)); near=abs(m)<h+75
    for c,d in oth: near&=abs(t-c)*1440>d/2+6
    best=(9e9,0.)
    for sh in np.arange(-7,7.01,.1):
        x=np.clip((h-abs(m[near]-sh))/ING[pl],0,1); X=np.c_[np.ones(near.sum()),m[near]/60,(m[near]/60)**2,x]; b,*_=np.linalg.lstsq(X,W[near],rcond=None); r=W[near]-X@b; r=np.clip(r,*np.percentile(r,[2,98])); best=min(best,((r@r),sh))
    m=m-best[1]; SH[(v,pl)]=round(best[1]*60)
    k=[(ed[:-1]>=a-1e-6)&(ed[:-1]<b-1e-6) for a,b in zip(EDG[:-1],EDG[1:])]; f=np.array([F[:,:-1][:,q].sum(1) for q in k]).T; w=f.sum(1); free=np.ones(len(t),bool)
    for c,d in oth: free&=abs(t-c)*1440>d/2+10
    ins=(abs(m)<h-ING[pl]-1)&free; out=(abs(m)>h+2)&(abs(m)<h+75)&free; 
    if ins.sum()<25 or out.sum()<40: return None
    lw=np.log(w); y=np.log(f)-lw[:,None]; D=np.zeros(35); S=np.zeros(35)
    for c in range(35):
        q=y[:,c]; g=ins|out; s=1.4826*np.median(abs(np.diff(q[g])))/2**.5; md=np.array([np.median(q[max(0,i-7):i+8]) for i in range(len(q))]); ok=abs(q-md)<4*s
        X=np.c_[np.ones(len(t)),m/60,(m/60)**2,ins,ha]; a=g&ok; b,*_=np.linalg.lstsq(X[a],q[a],rcond=None); r=q[a]-X[a]@b; Ci=np.linalg.inv(X[a].T@X[a]); D[c]=-b[3]*1e6; S[c]=r.std()*Ci[3,3]**.5*1e6
    return D,S     # excess loss of light of the channel over white, ppm
if __name__=='__main__':
    VV=['01331001','01331002','01331003','01331104','06456001','06456002','06456003','06456004','06456005','06456015','09256006','09256007','09256008','09256009','09256010','09256011','09256012','09256013','12492001']
    E={v:colour(v,4) for v in VV}; B={v:colour(v,1) for v in VV}; print('shift against forecast, s: e',[SH.get((v,4)) for v in VV],'b',[SH.get((v,1)) for v in VV]); print('e',sum(x is not None for x in E.values()),'b',sum(x is not None for x in B.values()))
    Z=np.load('data/tmpl_e_250_0.1.npz',allow_pickle=True); nm=[tuple(x) for x in Z['name']]; T=Z['t']; prs=[v for v in VV if E[v] and B[v]]; bm=np.average([B[v][0] for v in VV if B[v]],axis=0,weights=[1/B[v][1]**2 for v in VV if B[v]])*fb
    pair=np.array([E[v][0]-fb*B[v][0] for v in prs]); ps=np.array([np.hypot(E[v][1],fb*B[v][1]) for v in prs]); ev=[v for v in VV if E[v]]; single=np.array([E[v][0]-bm for v in ev]); ss=np.array([E[v][1] for v in ev]); w=(EDG[1:]+EDG[:-1])/2
    def amp(Y,S,t,lin=True):   # per visit: template + constant + straight line in ln(wavelength); then weighted mean over visits
        a=[];e=[]
        for y,s in zip(Y,S): X=np.c_[t,np.ones(35),np.log(w)][:,:3 if lin else 2]; C=np.linalg.inv((X/s[:,None]**2).T@X); b=C@((X/s[:,None]**2).T@y); a.append(b[0]); e.append(C[0,0]**.5)
        a,e=np.array(a),np.array(e); return a,e
    rs=np.random.default_rng(4); out={}
    for tag,Y,S in (('pairs e-b',pair,ps),('e minus mean b',single,ss),('b alone (control)',np.array([fb*(B[v][0]) -bm for v in VV if B[v]]),np.array([fb*B[v][1] for v in VV if B[v]]))):
        for n in (('CO2',1e-2,1.),('CO2',4e-4,1.),('CO2',1.,1.),('CO2',1e-2,.1),('CH4',.06,1.5),('CH4',.06,.01),('CH4',1e-3,1.),('H2O',1e-3,1.)):
            a,e=amp(Y,S,T[nm.index(n)]); wt=1/(e**2+max(0,a.var()-np.mean(e**2))); m=(a*wt).sum()/wt.sum(); med=np.median(a); ms=np.std([np.median(a[rs.integers(0,len(a),len(a))]) for _ in range(2000)]); bs=[(lambda i:(a[i]*wt[i]).sum()/wt[i].sum())(rs.integers(0,len(a),len(a))) for _ in range(4000)]; s=max(np.std(bs),wt.sum()**-.5); out[tag+'|'+str(n)]=(float(m),float(s)); print('%-18s %-20s A %+.2f +- %.2f  excluded at %.1f, seen at %.1f, scatter/error %.2f, visits %d | median %+.2f +- %.2f excluded at %.1f'%(tag,'%s %g %g bar'%n,m,s,(1-m)/s,m/s,(((a-m)/e)**2).mean()**.5,len(a),med,ms,(1-med)/ms))
    json.dump(out,open('data/second.json','w')); print('RESULT second program',len(out))
