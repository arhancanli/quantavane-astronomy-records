"""Second program, shares no code with core.py. Orbits: JPL Horizons barycentric elements at discovery (new), printed Table 1 of the 2021 paper (old).
Bias: random orientations and times thrown forward onto a sky map of finds (5 deg cells) and counted by how many finds there are at least as faint.
Prior and posterior by random parameter vectors. Mode a: result. Mode b: artificial surveys (footprints known only to the simulator)."""
import json,re,sys,numpy as np
rng=np.random.default_rng(int(sys.argv[2]) if len(sys.argv)>2 else 77); R=np.radians
T1="""2000CR105 218 0.80 22.8 128.3 85.0|2003VB12 479 0.84 11.9 144.3 95.8|2004VN112 319 0.85 25.6 66.0 32.8|2010GB174 351 0.86 21.6 130.8 118.2|2012VP113 258 0.69 24.1 90.7 24.2|2013FT28 312 0.86 17.3 217.8 258.3|2013RA109 458 0.90 12.4 104.7 7.5|2013SY99 694 0.93 4.2 29.5 61.6|2013UT15 197 0.78 10.7 192.0 84.1|2014SR349 302 0.84 18.0 34.8 15.7|2015RX245 412 0.89 12.1 8.6 73.7"""
J=json.load(open('data/sbdb_tno_20261223.json')); ix={k:i for i,k in enumerate(J['fields'])}; Hm={}
for r in J['data']:
    m=re.search(r'(\d{4}) ([A-Z]{2}\d*)\)',r[ix['full_name']])
    if m and r[ix['H']]: Hm[m.group(1)+m.group(2)]=float(r[ix['H']])
def hor(n):
    s=open('data/hor/%s.txt'%n).read(); v=[float(x) for x in s.split('$$SOE')[1].split('$$EOE')[0].split(',')[2:] if x.strip()]  # EC QR IN OM W Tp N MA TA A AD PR
    return dict(n=n.replace('_',''),e=v[0],a=v[9],i=R(v[2]),O=R(v[3]),w=R(v[4]),nu=R(v[8]),H=Hm[n.replace('_','')])
NEW=[hor(n) for n in '2016_SD106 2017_OF201 2018_VM35 2021_DK18 2021_RR205 2023_KQ14 2024_FX28 2025_LS2'.split()]
OLD=[]
for l in T1.split('|'):
    f=l.split(); a,e,i,O,vp=map(float,f[1:]); OLD.append(dict(n=f[0],a=a,e=e,i=R(i),O=R(O),w=R(vp-O),H=Hm[f[0]])); h=hor(f[0][:4]+'_'+f[0][4:]); d=lambda x,y:abs((np.degrees(x-y)+180)%360-180)
    if sys.argv[1]=='a': print(f[0],'printed table minus Horizons: varpi %.1f node %.1f incl %.1f deg, a %.0f / %.0f'%(d(R(vp),h['O']+h['w']),d(R(O),h['O']),np.degrees(abs(R(i)-h['i'])),a,h['a']))
def place(i,O,w,nu): u=w+nu; return (O+np.arctan2(np.sin(u)*np.cos(i),np.cos(u)))%(2*np.pi),np.arcsin(np.sin(u)*np.sin(i))
# map of finds: place at discovery from data/prep is program 1; here from the JPL elements directly, heliocentric two-body to the half month of the name
def findmap(cut=None):
    P=[]
    for r in J['data']:
        m=re.search(r'(\d{4}) ([A-Z])[A-Z]\d*\)?',r[ix['full_name']]); 
        if not m or not r[ix['H']]: continue
        y=int(m.group(1)); k='ABCDEFGHJKLMNOPQRSTUVWXY'.index(m.group(2)); jd=2451544.5+365.25*(y-2000)+15.2*k+7.6
        if cut and jd>=cut: continue
        if any(r[ix[x]] is None for x in ('a','e','i','om','w','ma','epoch')): continue
        a,e,i,O,w,M,ep=[float(r[ix[x]]) for x in ('a','e','i','om','w','ma','epoch')]; M=R(M)+0.01720209895/a**1.5*(jd-ep); M=(M+np.pi)%(2*np.pi)-np.pi; E=M
        lo,hi=-np.pi,np.pi
        for _ in range(45):
            E=(lo+hi)/2; 
            if E-e*np.sin(E)>M: hi=E
            else: lo=E
        nu=2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2)); L,b=place(R(i),R(O),R(w),nu); d=a*(1-e*np.cos(E))
        if d>30: P.append((L,b,float(r[ix['H']])+5*np.log10(d*(d-.95))))
    return np.array(P)
NL=72; NBb=60; VG=np.arange(18,28.01,.1)
def cell(L,b): return (np.asarray(L)/(2*np.pi)*NL).astype(int)%NL,np.clip(((np.degrees(b)+90)/3).astype(int),0,NBb-1)
def cum(P):
    H=np.zeros((NL,NBb,len(VG)+1),np.float32); c=cell(P[:,0],P[:,1]); np.add.at(H,(c[0],c[1],np.clip(np.searchsorted(VG,P[:,2]),0,len(VG))),1); H=H[:,:,::-1].cumsum(2)[:,:,::-1]   # finds with V >= grid
    ar=np.sin(R(np.arange(NBb+1)*3-90)); return H/(ar[1:]-ar[:-1])[None,:,None]
def throw(o,N,rng):
    a,e=o['a'],o['e']; nu=np.linspace(0,np.pi,2000); r=a*(1-e*e)/(1+e*np.cos(nu)); ok=o['H']+5*np.log10(r*(r-1))<27; g=nu[ok]; w=np.cumsum(r[ok]**2); f=np.interp(rng.random(N)*w[-1],w,g)*rng.choice([-1,1],N)
    O=rng.random(N)*2*np.pi; vp=rng.random(N)*2*np.pi; L,b=place(o['i'],O,vp-O,f); r=a*(1-e*e)/(1+e*np.cos(f)); return O,vp,f,L,b,o['H']+5*np.log10(r*(r-1))
def weights(C,L,b,V): c=cell(L,b); return C[c[0],c[1],np.clip(np.searchsorted(VG,V),0,len(VG))]
S16=np.sin(R(16)); 
def prior(n): return np.stack([rng.random(n)*2*np.pi,rng.random(n)*4,rng.random(n)*2*np.pi,rng.random(n)*4],1)
def lnf(t,o,vp,O): return t[:,1]*np.cos(np.subtract.outer(vp,t[:,0]))+t[:,3]*np.sin(o['i'])/S16*np.cos(np.subtract.outer(O,t[:,2]))
def norm(t,o,C,N=60000,keep=2500):
    O,vp,f,L,b,V=throw(o,N,rng); w=weights(C,L,b,V); k=rng.choice(N,keep,p=w/w.sum()); return np.log(np.exp(lnf(t,o,vp[k],O[k])).mean(0))
def four(o,O,w,nu,i):
    L,b=place(i,O,w,nu); u=(w+nu)%(2*np.pi); u2=(np.pi-u)%(2*np.pi); O2=L-np.arctan2(np.sin(u2)*np.cos(i),np.cos(u2)); return np.array([O+u-nu,O+u+nu,O2+u2-nu,O2+u2+nu]),np.array([O,O,O2,O2])
def terms(t,o,C,q=None):
    q=q or o; v,O=four(o,q['O'],q['w'],q['nu'],o['i']); x=lnf(t,o,v,O); m=x.max(0); return x[0]-m-np.log(np.exp(x-m).mean(0)),x[0]-norm(t,o,C)
def avg(lw,x): m=(lw+x).max(); m2=lw.max(); return np.exp(m-m2)*np.exp(lw+x-m).sum()/np.exp(lw-m2).sum()
if sys.argv[1]=='a':
    C0=cum(findmap(2459446.5)); C1=cum(findmap()); print('finds',len(findmap()),'before 20 Aug 2021',len(findmap(2459446.5))); t=prior(6000); lw=np.zeros(6000)
    for o in OLD: lw+=lnf(t,o,np.array([o['O']+o['w']]),np.array([o['O']]))[0]-norm(t,o,C0)
    p=np.exp(lw-lw.max()); p/=p.sum(); print('old: evidence %.1f to 1, varpi direction %.0f, mean k %.2f, node %.0f, mean kp %.2f, effective vectors %.0f'%(np.exp(lw).mean(),np.degrees(np.angle((p*np.exp(1j*t[:,0])).sum()))%360,(p*t[:,1]).sum(),np.degrees(np.angle((p*np.exp(1j*t[:,2])).sum()))%360,(p*t[:,3]).sum(),1/(p**2).sum()))
    A=np.zeros(6000);B=A.copy()
    for o in NEW: a,b=terms(t,o,C1); A+=a;B+=b; print('  %s varpi %.0f node %.0f BF1 %.2f BF2 %.2f'%(o['n'],np.degrees(o['O']+o['w'])%360,np.degrees(o['O']),avg(lw,a),avg(lw,b)))
    print('RESULT2 BF1 %.4g BF2 %.4g ; all 19 evidence %.3g to 1'%(avg(lw,A),avg(lw,B),np.exp(lw+B).mean()))
if sys.argv[1]=='b':
    # artificial surveys: eight patches at random longitudes with their own depth and one shallow wide survey; ordinary bodies are found first, they alone build the map
    out=[]
    for trial in range(int(sys.argv[3])):
        pa=[(rng.random()*2*np.pi,R(rng.normal(0,8)),R(rng.uniform(4,20)),rng.uniform(23.3,25.5)) for _ in range(rng.integers(3,9))]; gl=rng.random()*2*np.pi
        def seen(L,b,V):
            s=(V<22.3)&(np.abs(np.angle(np.exp(1j*(L-gl))))>.35)&(np.abs(np.angle(np.exp(1j*(L-gl-np.pi))))>.35)
            for l0,b0,rad,d in pa: s|=(V<d)&(np.sin(b)*np.sin(b0)+np.cos(b)*np.cos(b0)*np.cos(L-l0)>np.cos(rad))
            return s
        n=900000; i=np.abs(rng.normal(0,1,n))*np.where(rng.random(n)<.4,R(3),R(14))+.002; L,b=place(i,rng.random(n)*6.2832,rng.random(n)*6.2832,rng.random(n)*6.2832); d=rng.uniform(33,55,n); V=4+np.log10(1+rng.random(n)*(10**(.8*6.5)-1))/.8+5*np.log10(d*(d-1)); s=seen(L,b,V); C=cum(np.stack([L[s],b[s],V[s]],1)[:6000]); 
        if trial==0: print('ordinary finds in the first artificial survey',s.sum())
        t=prior(1500); t0=prior(1); 
        th=np.array([[R(67),1.85,R(97),1.6]]); tt=np.concatenate([np.stack([th[0,0]+rng.normal(0,.35,1500),np.clip(rng.normal(1.85,.6,1500),.1,4),th[0,2]+rng.normal(0,.5,1500),np.clip(rng.normal(1.6,.6,1500),.1,4)],1)]); k0=rng.integers(1500)
        res=[]
        for planet in (0,1):
            A=np.zeros(1500);B=A.copy()
            for o in NEW:
                for _try in range(40):
                    O,vp,f,L,b,V=throw(o,60000,rng); w=seen(L,b,V)*1.0
                    if w.sum()>20 and weights(C,L,b,V).sum()>20: break
                    o=NEW[rng.integers(len(NEW))]
                if planet: w=w*np.exp(lnf(tt[k0:k0+1],o,vp,O)[:,0])
                j=rng.choice(60000,p=w/w.sum()); q=dict(O=O[j],w=vp[j]-O[j],nu=f[j]); a,bb=terms(tt,o,C,q); A+=a;B+=bb
            res+=[avg(np.zeros(1500),A),avg(np.zeros(1500),B)]
        out.append(res)
    x=np.array(out); print('artificial surveys',len(x)); 
    for lab,c in (('none BF1',0),('none BF2',1),('planet BF1',2),('planet BF2',3)): v=x[:,c]; print('%-10s mean %.2f median %.3g  >10 %.3f  <1/10 %.3f  <1/50 %.3f'%(lab,v.mean(),np.median(v),(v>10).mean(),(v<.1).mean(),(v<.02).mean()))
