import sys,os,json,pickle,time; C2=os.path.dirname(os.path.abspath(__file__))+'/'; sys.path[:0]=[C2]; import numpy as np, ry3_fit as F, ry3_run as R, ry3_model as M
V,ld,sig=pickle.load(open(C2+'prep.pkl','rb')); WL=R.WL; OPT=('main','v1','v2','v4','v5','v6'); f=C2+'map.json'; out=json.load(open(f)) if os.path.exists(f) else {}; OTH=[R.TT[q] for q in (R.CH,R.CO,R.H2)]
S={}
S['Titan mix 6% CH4 1.5 bar, lane']=('CH4',R.TT[R.CH])
def add(nm,g,mix,ps,**k): t,i=M.spec(mix,ps,**k); S[nm]=(g,t); print('%-52s mu %.1f H %.1f km floor %s range %3.0f ppm, corr with lane template %.3f'%(nm,i['mu'],i['H'],i['floor'] and round(i['floor'],2),np.ptp(t),np.corrcoef(t,R.TT[R.CH if g=='CH4' else R.CO])[0,1]),flush=True)
add('own 6% CH4 1.5 bar, plain','CH4',{'CH4':.06},1.5,physics=False); add('own 6% CH4 1.5 bar, N2 and refraction','CH4',{'CH4':.06},1.5); add('own 6% CH4 1.5 bar, adiabat 280-200 K','CH4',{'CH4':.06},1.5,ad=True)
for x,p in ((1e-4,100.),(1e-5,100.),(1e-4,10.)): add('printed best fit CH4 %g, %g bar N2, no refraction'%(x,p),'CH4',{'CH4':x},p*1.0); 
for k in list(S):
    if k.startswith('printed'): del S[k]
import copy
_b=M.spec
def norefr(mix,ps):   # their forward models: N2 absorption, no refraction
    a=M.np.sqrt; s=M.RP; q=52.855; src=M.spec.__code__; g=dict(M.__dict__); import inspect; exec(inspect.getsource(M.spec).replace('blocked=bend>1/52.855','blocked=np.zeros(nl,bool)'),g); return g['spec'](mix,ps)
for x,p in ((1e-4,100.),(1e-5,100.),(1e-4,10.)):
    t,i=norefr({'CH4':x},p); S['printed CH4 %g in %g bar N2, no refraction'%(x,p)]=('CH4',t); t2,i2=M.spec({'CH4':x},p); S['printed CH4 %g in %g bar N2, refraction'%(x,p)]=('CH4',t2); print('printed',x,p,'range without/with refraction %.0f %.0f ppm'%(np.ptp(t),np.ptp(t2)))
add('CH4 0.1% 1 bar, N2 and refraction','CH4',{'CH4':1e-3},1.); add('CO2 1% 1 bar, N2 and refraction','CO2',{'CO2':.01},1.); add('CO2 400 ppm 1 bar, N2 and refraction','CO2',{'CO2':4e-4},1.); add('CO2 100% 1 bar','CO2',{'CO2':1.},1.); add('CO2 100% 6 mbar (Mars)','CO2',{'CO2':1.},.006); add('CO2 100% 100 mbar','CO2',{'CO2':1.},.1); add('CO2 400 ppm + CH4 2 ppm + H2O 10 ppm, 1 bar','CO2',{'CO2':4e-4,'CH4':2e-6,'H2O':1e-5},1.)
for T in (200,300): add(f'own 6% CH4 1.5 bar at {T} K','CH4',{'CH4':.06},1.5,T=T); add(f'CO2 1% 1 bar at {T} K','CO2',{'CO2':.01},1.,T=T)
PS=[1e-3,3e-3,1e-2,3e-2,.1,.3,1.]; FR=dict(CH4=[1e-5,1e-4,1e-3,1e-2,.06,.3],CO2=[1e-5,1e-4,4e-4,1e-3,1e-2,.1,1.])
for g in FR:
    for x in FR[g]:
        for p in PS: S['map|%s|%g|%g'%(g,x,p)]=(g,M.spec({g:x},p)[0])
t0=time.time()
for nm,(g,T) in S.items():
    if nm in out: continue
    r={}
    for o in OPT:
        w=F.weights(T,WL,sig) if o not in('v4','v5') else F.weights(T,WL,sig,[OTH[1],OTH[2]] if g=='CH4' else [OTH[0],OTH[2]]) if o=='v4' else F.bandw(T,WL,g); lab,x,C,*_=F.depths(V,R.series(V,w),o); c,_=R.combos(lab,x,C,V); r[o]={k:[float(q) for q in v[:5]] for k,v in c.items()}
    out[nm]=r; json.dump(out,open(f,'w'))
    if not nm.startswith('map'):
        wk=lambda k: min(r[o][k][4] for o in OPT); print('%-52s'%nm,' | '.join('%s %+.2f+-%.2f excl %.1f weakest %.1f'%(k.replace(' - mean b','-mb'),*r['main'][k][:2],r['main'][k][4],wk(k)) for k in ('e old','e new','e all','e all - mean b','pairs')),flush=True)
for g in FR:
    print(g,'excluded, sigma: main e all / weakest over 6 variants x (e all, e - mean b, pairs); pressure bar',PS)
    for x in FR[g]: print('  %7.0e '%x,' '.join('%4.1f/%4.1f'%(out[k]['main']['e all'][4],min(out[k][o][c][4] for o in OPT for c in ('e all','e all - mean b','pairs'))) for p in PS for k in ['map|%s|%g|%g'%(g,x,p)]))
print('RESULT map',len(out),'seconds',round(time.time()-t0))
