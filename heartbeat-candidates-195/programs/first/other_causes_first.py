"""what else could make the signal: (1) spots or rotation locked to the orbit = plain waves at P and P/2 (4 free numbers, as many as the tide), (2) light and heat from the companion without a tide = r^-2 with its phase term (3 free numbers), (3) a wrong period: odd and even passages must be equally strong, and P/2 must not fit better. eclipses cut."""
from hbx import *; import collections
sys.path.insert(0,H0+'paper'); eye=json.load(open(F2+'out/eye_final.json')); D=[o for o in map(json.loads,open(F2+'out/stars.jsonl')) if eye[o['id']] in 'ye' and not o['edom']]; R={(r:=json.loads(l))['id']:r for l in open(H0+'results/full/results.jsonl')}; out=[]
for o in D:
    r=R[o['id']]; v=S.verdict(r); z=np.load(F2+f"data/lc/{o['id']}.npz"); t,y,sec=z['t'],z[v['nm']].astype(float),z['sec']; ph=((t-v['T0'])/v['P']+.5)%1-.5; q=np.ones(len(t),bool)
    for x,d,h in o['ecl']: q&=np.abs((ph-x+.5)%1-.5)>max(h,.01)+1/24/v['P']
    F=T.Fit(t[q],y[q],sec[q],r['e'],r['w']); x=(F.t-v['T0'])/v['P']; cy=np.floor(x+.5); p=x-cy; W=F.wt[:,None]; pj=lambda B:(B*W)-F.Q@(F.Q.T@(B*W))
    def rs(B): B=pj(B); c=np.linalg.lstsq(B,F.r,rcond=None)[0]; e=F.r-B@c; return e@e,c
    b=np.array([np.interp(p,F.ph,a) for a in F.B]).T; r0=F.r@F.r; tide,c=rs(b); w=np.array([f(2*np.pi*k*p) for k in(1,2) for f in(np.cos,np.sin)]).T; wave,_=rs(w); nu=np.unwrap(T.kep(r['e'])[1]); rr=T.kep(r['e'])[2]; n_=np.interp(p,F.ph,nu); r2=np.interp(p,F.ph,rr**-2); heat,_=rs(np.c_[b[:,0],r2,r2*np.sin(n_+F.w)]); both,_=rs(np.c_[b,r2,r2*np.sin(n_+F.w)])
    m=b[:,1:]@c[1:]; od=cy%2==0; oe=np.c_[m*od,m*~od]; _,k=rs(np.c_[b[:,0],oe]) if od.sum()>100 and (~od).sum()>100 else (0,[0,np.nan,np.nan])
    p2=((F.t-v['T0'])/(v['P']/2)+.5)%1-.5; half,_=rs(np.array([np.interp(p2,F.ph,a) for a in F.B]).T); n=len(F.r)
    out.append(dict(id=o['id'],e=r['e'],P=v['P'],teff=o['teff'],n=n,tide=1-tide/r0,wave=1-wave/r0,heat=1-heat/r0,both=1-both/r0,half=1-half/r0,odd=float(k[1]),even=float(k[2]),z=o['z']))
json.dump(out,open(F2+'out/fakes.json','w')); g=lambda k: np.array([a[k] for a in out],float); ti,wa,he,ha,e=g('tide'),g('wave'),g('heat'),g('half'),g('e'); print('stars',len(out),'share of the variance explained, median: tide %.2f waves %.2f heat %.2f P/2 %.2f'%tuple(np.median(a) for a in(ti,wa,he,ha)))
dl=lambda alt:(np.log((1-alt)/(1-ti))*g('n')/6); 
for nm,a in (('plain waves',wa),('heat without tide',he),('half the period',ha)): d=dl(a); print('%-18s fits as well or better (delta chi2 with 6-hour correlation < 9): %d stars; e<0.35: %d of %d, e>0.35: %d of %d'%(nm,(d<9).sum(),((d<9)&(e<.35)).sum(),(e<.35).sum(),((d<9)&(e>=.35)).sum(),(e>=.35).sum()))
od,ev=g('odd'),g('even'); k=np.isfinite(od)&np.isfinite(ev); ra=(od-ev)[k]/(np.abs(od+ev)[k]/2); print('odd against even passages: median |difference| %.2f of the size, above 0.5:'%np.median(np.abs(ra)),[(out[i]['id'],round(od[i],2),round(ev[i],2)) for i in np.nonzero(k)[0] if abs(od[i]-ev[i])>.5*abs(od[i]+ev[i])/2][:12])
