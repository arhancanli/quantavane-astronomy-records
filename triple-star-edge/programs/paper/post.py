"""Curves, the table of predicted velocities and the folded visits. args: folder of the second program, work folder, table folder"""
import sys,json; W,OUT=sys.argv[2],sys.argv[3]; sys.argv=[sys.argv[0],sys.argv[1],W,'0']; src=open(__file__.replace('post.py','nbody_fit.py')).read().split("if __name__")[0]; exec(src)
import datetime as dt
J0=2457936.875; jd=np.arange(2461406.5,2461406.5+182,2.); N=json.load(open(W+'/nbody_fit.json')); K=json.load(open(W+'/kepler_rv.json')); vis={r['date_2027']:r for r in csv.DictReader(open(W+'/visible.csv'))}
for node in('listed','turned'):
    z=np.load(W+'/nbody_draws_%s.npz'%node); V=np.array([star1(y,jd-J0)[1][:,2]*KMS for y in z['draws'][:70]]); np.savez(W+'/nbody_curve_%s.npz'%node,jd=jd,med=np.median(V,0),lo=np.percentile(V,16,axis=0),hi=np.percentile(V,84,axis=0))
rows=[]
for k,j_ in enumerate(N['listed']['jd']):
    d=(dt.date(2027,1,1)+dt.timedelta(int(j_-2461406.5))).isoformat(); r=dict(date_0h_UT=d,jd=j_)
    for node,l in(('listed','172'),('turned','116')): r['v_tilt%s_kms'%l]=round(N[node]['v_draw_med'][k],2); r['error_tilt%s'%l]=round(N[node]['v_draw_sd'][k],2)
    ks=[2461451.5+14*q for q in range(-1,6)]+[2461526.5]
    for l in('172','116'): r['v_two_separate_ellipses_tilt%s'%l]=round(K[l]['v'][ks.index(j_)],2) if j_ in ks else ''
    r.update({q:vis[d][q] for q in('hours_LaSilla_above30','hours_LaPalma_above20','hours_LaPalma_above25')} if d in vis else {}); rows.append(r)
rows.sort(key=lambda r:r['jd']); w=csv.DictWriter(open(OUT+'/predicted_velocities.csv','w'),fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
for r in rows: print(*r.values())
# folded visits: outer orbit of the star taken off, both signs of the inner orbit
P=g('Pi'); q=lambda k:float(T[k][j])
def kc(t,P,e,a,inc,w_,T0): E=kep(2*np.pi*(t-T0)/P,e); nu=2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2)); return 29.7847*a/q('plx')*np.sin(R(inc))/(P/365.25)/np.sqrt(1-e*e)*(np.cos(nu+R(w_))+e*np.cos(R(w_)))
O_=np.median(np.load(D+'mc_%s.npy'%ID),0); To=lambda t:kc(t,O_[0],O_[1],O_[2],O_[3],O_[5],O_[13]*O_[0]/2/np.pi); Ti=lambda t:kc(t,O_[6],O_[7],O_[8],O_[9],O_[11],O_[14]*O_[6]/2/np.pi)
y=vv+To(tv); s_=sv; w_=1/s_**2; gm=((y-Ti(tv))*w_).sum()/w_.sum(); gp=np.linspace(0,1,120); t0=O_[14]*O_[6]/2/np.pi; np.savez(W+'/rv_phase.npz',ph=((tv-t0)/O_[6])%1,r=y-gm,s=s_,gp=gp,g172=Ti(t0+gp*O_[6]),gamma=gm); print('gamma',gm,'chi2 172',(((y-gm-Ti(tv))/s_)**2).sum(),'116',min((((y-c-0+Ti(tv))/s_)**2).sum() for c in np.linspace(gm-2,gm+2,81)),'no inner orbit',min((((y-c)/s_)**2).sum() for c in np.linspace(gm-2,gm+2,81)))
