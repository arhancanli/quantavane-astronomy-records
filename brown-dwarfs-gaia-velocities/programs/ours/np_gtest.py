# RULE2 B: Gaia epoch velocities against the orbit, sign fixed by APOGEE
import sys; sys.path.insert(0,'code'); from np_samp import *
vis,el,B=load(); S=json.load(open('data/samp_A.json')); DG=json.load(open('data/gfore.json')); out={}
def gls(t,v,w,fr):
    W=w/w.sum(); y=v-(W*v).sum(); YY=(W*y*y).sum(); P=[]
    for f in fr:
        a=2*np.pi*f*(t-t[0]); c,s=np.cos(a),np.sin(a); c=c-(W*c).sum(); s=s-(W*s).sum(); A=np.array([[(W*c*c).sum(),(W*c*s).sum()],[(W*c*s).sum(),(W*s*s).sum()]]); b=np.array([(W*y*c).sum(),(W*y*s).sum()]); P.append(b@np.linalg.solve(A+1e-12*np.eye(2),b)/YY)
    return np.array(P)
for s in json.load(open('data/ids16.json')):
    t=B[s]; r=el[(s,t['st'])]; g=[(a,b) for a,b in zip(csv.DictReader(open(f'data/gaia_rv/{s}_blind.csv')),csv.DictReader(open(f'data/gaia_rv/{s}_rv.csv'))) if a['rv_validity_flag']=='True' and a['outlier_status']=='0' and b['radial_velocity'] not in('','None')]
    assert all(a['obs_time_rv']==b['obs_time_rv'] for a,b in g); jd=np.array([F(a['obs_time_rv']) for a,b in g])+2455197.5; e=np.array([F(a['radial_velocity_error']) for a,b in g]); V=np.array([F(b['radial_velocity']) for a,b in g]); sgn=S[s]['sgn']
    rng=np.random.default_rng(5); p=Post(r,jd,V,e); Y0=np.vstack([np.zeros((1,p.d)),rng.normal(size=(4000,p.d))])
    def go(p):
        c,ok=p.chi(Y0,float(sgn)); o=np.argsort(c+(Y0**2).sum(1)+1e9*~ok)[:3]; st=[np.zeros(p.d)]+[Y0[i] for i in o]; nm=.5*p.d*np.log(2*np.pi)
        a=p.run(float(sgn),sgn,st,rng); b=p.run(float(-sgn),-sgn,st,rng,3000,5); D=V-(V@p.w)/p.w.sum(); l0=-.5*(D*D)@p.w
        n=p.d  # free f of either sign: two one-sided runs joined by their evidence
        j1=p.run(None,sgn,st,rng); j2=p.run(None,-sgn,st,rng); w1,w2=np.exp(j1[3]-max(j1[3],j2[3])),np.exp(j2[3]-max(j1[3],j2[3])); f=np.r_[j1[0][:,n],-j2[0][:,n]]; w=np.r_[j1[1]*w1,j2[1]*w2]; w/=w.sum(); fh=(w*f).sum(); return a[3]-nm-l0,b[3]-nm-l0,fh,np.sqrt((w*(f-fh)**2).sum()),a,l0
    r1=go(p); cb=np.nanmin(p.chi(r1[4][0],float(sgn))[0]); red=max(cb/(len(V)-1),1.); 
    if red>1: p=Post(r,jd,V,e*np.sqrt(red)); r1=go(p)
    la,lb,fh,sf,a,l0=r1; v='WITNESS' if la>=3 and abs(fh-1)<=2*sf else 'AGAINST' if max(-la,lb-la)>=5 else 'MUTE'; txt=''
    if DG[s]>=5:
        base=np.ptp(jd); fr=np.arange(1/(1.5*base),1/20,.05/base); P=gls(jd,V,p.w,fr); pk=[i for i in range(1,len(P)-1) if P[i]>P[i-1] and P[i]>=P[i+1]]; pk.sort(key=lambda i:-P[i]); txt='peaks (d, power): '+', '.join(f"{1/fr[i]:.0f} {P[i]:.2f}" for i in pk[:3])
    out[s]=dict(D=DG[s],n=len(V),dl=la,opp=la-lb,f=fh,sf=sf,red=red,v=v,med=float(np.median(e)),mean=float((V@p.w)/p.w.sum())); print(s,f"P {t['P']:.0f} n {len(V)} D_G {DG[s]:.1f} errors x{np.sqrt(red):.2f} | lnL(dark)-lnL(still) {la:.1f}, against other sign {la-lb:.1f} | f {fh:.2f}+-{sf:.2f} | {v} {txt}",flush=True)
json.dump(out,open('data/gtest.json','w')); w=[o for o in out.values()]; ww=np.array([1/o['sf']**2 for o in w]); f=np.array([o['f'] for o in w]); print('all 16 together: mean f %.2f +- %.2f, chi2 about 1: %.1f'%((ww*f).sum()/ww.sum(),ww.sum()**-.5,(ww*(f-1)**2).sum())); k=[i for i,s in enumerate(out) if B[s]['st']!='AstroSpectroSB1']; print('the 13 pure light-centre orbits: mean f %.2f +- %.2f'%((ww*f)[k].sum()/ww[k].sum(),ww[k].sum()**-.5)); print('RESULT gtest',collections.Counter(o['v'] for o in w))
