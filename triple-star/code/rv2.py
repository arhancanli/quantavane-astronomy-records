import json,numpy as np; from scipy.optimize import least_squares
R=json.load(open('data/epoch_RvsEpochParametersSingle_421.json')); I=json.load(open('data/inner_421.json')); Pi,Ti=I['P'],I['T0']
t=np.array([r['obs_time_rv']+r['obs_time_bary_corr']/86400e9 for r in R])-1802.5; v=np.array([r['radial_velocity'] for r in R]); e=np.array([r['radial_velocity_error'] for r in R]); w=1/np.hypot(e,12.)
def lin(c,v=v): A=np.array(c).T*w[:,None]; q,*_=np.linalg.lstsq(A,v*w,rcond=None); r=v*w-A@q; return r@r,q,np.sqrt(np.diag(np.linalg.inv(A.T@A)))
o=np.ones(len(t)); si=np.sin(2*np.pi*(t-Ti)/Pi); S=lambda p:[np.sin(2*np.pi*t/p),np.cos(2*np.pi*t/p)]
print('errors now include 12 km/s extra scatter; constant %.1f, inner %.1f, inner+77.613 %.1f (48 pts)'%(lin([o])[0],lin([o,si])[0],lin([o,si]+S(77.613))[0]))
for p in (1009.01,504.505,336.337,168.168,77.616): print('  outer period that fits the two dips %.2f: chi2 %.1f'%(p,lin([o,si]+S(p))[0]))
fr=np.linspace(1/2500,1/5,12000); base=lin([o,si]); X=np.array([lin([o,si]+S(1/f))[0] for f in fr]); print('blind outer period %.3f chi2 %.1f'%(1/fr[X.argmin()],X.min()))
rng=np.random.default_rng(0); A=np.array([o,si]).T*w[:,None]; res=v-(np.array([o,si]).T@base[1]); f2=np.linspace(1/2500,1/5,2500); cnt=0; one=0
for _ in range(120):
    k=rng.permutation(len(t)); vv=np.array([o,si]).T@base[1]+res[k]; m=min(lin([o,si]+S(1/f),vv)[0] for f in f2[::2]); cnt+=m<=X.min(); 
for _ in range(20000): k=rng.permutation(len(t)); vv=np.array([o,si]).T@base[1]+res[k]; one+=lin([o,si]+S(77.613),vv)[0]<=lin([o,si]+S(77.613))[0]
print('shuffled velocities as good anywhere 5-2500 d: %d of 120; at 77.613 d: %d of 20000'%(cnt,one))
c,q,s=lin([o,si,np.cos(2*np.pi*(t-3094.49)/77.613),np.sin(2*np.pi*(t-3094.49)/77.613)]); print('inner K %.1f+-%.1f; outer: cos %.1f+-%.1f (0 expected), sin %.1f+-%.1f (negative = third star in front at the dips); phase offset of the RV from the dips %.1f+-%.1f d'%(-q[1],s[1],q[2],s[2],q[3],s[3],77.613/2/np.pi*np.arctan2(q[2],-q[3]),77.613/2/np.pi*s[2]/np.hypot(q[2],q[3])))
print('period 4.649 (two alike eclipses)?: chi2 %.1f vs free phase at 2.3246 %.1f'%(min(lin([o]+S(2*Pi))[0],9e9),lin([o]+S(Pi))[0]))
