# referee: SOPHIE/ELODIE witness for BD+29 2346, Gaia epoch velocities with own GLS code, own star masses
import json,csv,math,re
import numpy as np
from npc_vel import *
from npc_swap import jac,test
r=json.load(open('vel.json')); B={}
for t in json.load(open(D+'test_A.json')):
    if t['sid'] in IDS and (t['sid'] not in B or t['sig']>B[t['sid']]['sig']): B[t['sid']]=t
el={(q['source_id'],q['solution_type']):q for g in('main','supp') for q in csv.DictReader(open(D+f'el_{g}.csv')) if q['source_id'] in IDS}
# 1. SOPHIE
s='1464103812327049984'; mu,L,_=orbit(el[(s,B[s]['st'])]); rows=[l.split('\t') for l in open('soph.tsv').read().splitlines()[3:]]; h=np.array([(2400000.5+float(x[3]) if float(x[3])<1e5 else 0,float(x[4]),0 if x[2].strip()=='S' else 1) for x in rows]); print('orbit BD+29: P %.0f+-%.0f e %.2f'%(mu[5],np.linalg.norm(L[5]),mu[3]))
S_=h[h[:,2]==0]; g1=S_[:,0]<2455900; ep=np.array([S_[g1,0].mean(),S_[~g1,0].mean(),h[h[:,2]==1,0].mean()]); vv=np.array([S_[g1,1].mean(),S_[~g1,1].mean(),h[h[:,2]==1,1].mean()]); print('epochs',ep,'velocities',vv.round(3),'spread inside',S_[g1,1].std().round(3),S_[~g1,1].std().round(3))
o=r[s]; jd=np.array(o['jd']); v=np.array(o['v']); sg=np.array(o['sg']); rng=np.random.default_rng(4)
for f in (1.,0.,None):
    ch,be=ens(o['sign']*(f if f is not None else 1.),0 if f is not None else 1,mu,L,jd,v,sg,rng,ns=1000); fac=(ch[:,7:8] if f is None else f)*o['sign']; p=mu+ch[:,:7]@L.T; ma=fac*vel(p,jd); w=1/sg**2; g=((v-ma)@w)/w.sum(); pr=fac*vel(p,ep)+g[:,None]; print('f',f,'predicted at the 3 old epochs',pr.mean(0).round(3),'+-',pr.std(0).round(3),'| difference SOPHIE2-SOPHIE1 predicted %.3f+-%.3f seen %.3f'%((pr[:,1]-pr[:,0]).mean(),(pr[:,1]-pr[:,0]).std(),vv[1]-vv[0]))
# joint: APOGEE + SOPHIE (one offset between surveys, floor 0.03 for SOPHIE epochs, 0.05 for ELODIE)
def joint(f):
    t=np.r_[jd,ep]; m,J=jac(mu,L,t); m=m*o['sign']; J=J*o['sign']; y=np.r_[v,vv]; s2=np.r_[sg**2,.05**2,.05**2,.08**2]; V=np.diag(s2)+f*f*J@J.T; Vi=np.linalg.inv(V); A=np.c_[np.r_[np.ones(len(v)),np.zeros(3)],np.r_[np.zeros(len(v)),np.ones(3)]]; q=y-f*m; N=A.T@Vi@A; b=np.linalg.solve(N,A.T@Vi@q); z=q-A@b; return z@Vi@z,-.5*(z@Vi@z)-.5*np.linalg.slogdet(V)[1]-.5*np.linalg.slogdet(N)[1],b[1]-b[0]
F_=np.linspace(-2,3,251); Q=[joint(x) for x in F_]; l=np.array([q[1] for q in Q]); p=np.exp(l-l.max()); p/=p.sum(); fm=(p*F_).sum(); print('BD+29 APOGEE+SOPHIE+ELODIE: f %.2f+-%.2f'%(fm,math.sqrt((p*(F_-fm)**2).sum())),'chi2 at f=1 %.1f for %d'%(joint(1.)[0],len(v)+3-2),'offset between surveys %.3f'%joint(1.)[2])
# 2. Gaia epoch velocities, sign fixed by APOGEE
for s,nm in zip(IDS,NM):
    a=list(csv.DictReader(open(D+f'gaia_rv/{s}_blind.csv'))); b=list(csv.DictReader(open(D+f'gaia_rv/{s}_rv.csv'))); d=np.array([(F(x['obs_time_rv'])+2455197.5,F(y['radial_velocity']),F(x['radial_velocity_error'])) for x,y in zip(a,b) if x['rv_validity_flag']=='True' and x['outlier_status']=='0' and y['radial_velocity'] not in('','None')]); mu,L,_=orbit(el[(s,B[s]['st'])]); m,J=jac(mu,L,d[:,0]); m*=r[s]['sign']; J*=r[s]['sign']; w=1/d[:,2]**2; red=max(1,(((d[:,1]-m-((d[:,1]-m)@w)/w.sum())**2)@w)/(len(d)-1))
    z=test(m,J,d[:,1],d[:,2]*math.sqrt(red)); print(f"Gaia velocities {nm:13s} n {len(d)} gain {z[1]:.1f} f {z[4]*z[2]:.2f}+-{z[3]:.2f}")
# 3. star masses: Mann 2019 (M_Ks), Torres 2010 (Teff, logg, [Fe/H]), giants g L / T^4
asp=json.load(open('aspcap.json')); mann=lambda K: 10**np.polyval([-2.13e-4,1.42e-4,7.87e-3,-8.43e-4,-0.208,-0.642],K-7.5); src={q['source_id']:q for q in csv.DictReader(open(D+'el_src.csv')) if q['source_id'] in IDS}
def torres(T,g,fe): X=math.log10(T)-4.1; return 10**(1.5689+1.3787*X+.4243*X*X+1.139*X**3-.1425*g*g+.01969*g**3+.1010*fe)
print('star | M_Ks | Gaia M1 | Mann | Torres | giants gL/T4 | companion mass with each star mass')
for s,nm in zip(IDS,NM):
    d=dict(x.split('=',1) for x in asp[s][0].split('; ') if '=' in x); mu,_,_=orbit(el[(s,B[s]['st'])]); K=float(d['Ksmag'])-float(d.get('Ak',0) or 0)*0-5*math.log10(100/mu[1]); T=float(d['Teff']); lg=float(d['logg']); fe=float(d.get('[Fe/H]',d['[M/H]'])); M1=r[s]['M1']; a=mu[0]/mu[1]
    c=lambda M: float(msolve(np.array([a]),mu[5],np.array([M]))[0])
    if B[s]['logg']<3.5:
        Mb=K+2.35 if T<4700 else K+2.2; Lum=10**(-.4*(Mb-4.74)); mg=10**(lg-4.438)*Lum/(T/5772)**4; mg2=10**(float(d['loggSp'])-4.438)*Lum/(T/5772)**4; est=[mg,mg2]; print(f"{nm:13s} {K:5.2f} | {M1:.2f} | giant: gL/T4 {mg:.2f} (raw gravity {mg2:.2f}) | [Fe/H] {fe:.2f} [a/M] {d['[a/M]']} | m2 {c(M1):.0f} -> {c(mg):.0f}, {c(mg2):.0f}")
    else:
        ma=mann(K); to=torres(T,lg,fe); print(f"{nm:13s} {K:5.2f} | {M1:.2f} | {ma:.2f}{'*' if K<4.0 else ''} | {to:.2f} | Teff {T:.0f} [Fe/H] {fe:.2f} | m2 {c(M1):.0f} -> {c(ma):.0f}, {c(to):.0f}")
print('RESULT mass')
