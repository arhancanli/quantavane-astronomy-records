"""Control: the same survey model on near-Earth objects. Predicted new finds per year against the real ones (JPL)."""
import numpy as np,json,re,sys; sys.path.insert(0,'code'); import iso_core as c
rows=json.load(open('data/sbdb_neo.json'))['data']; H=[];Y=[]
for f,h,fo,cl in rows:
    m=re.search(r'\((?:([12]\d{3}) [A-Z]{2}|\d{4} (?:P-L|T-))',f) or re.search(r'\b([12]\d{3}) [A-Z]{2}',f)
    y=int(m.group(1)) if m and m.group(1) else (int(fo[:4]) if fo else 0)
    if h: H.append(float(h)); Y.append(y)
H=np.array(H);Y=np.array(Y); print('near-Earth asteroids in JPL list',len(H),'found per year 2019-2026',[int((Y==y).sum()) for y in range(2019,2027)])
lin=open('data/granvik_5k.txt').read().split('\n'); hd=lin[0].lstrip('!#').split(); D=[l.split() for l in lin[1:] if l.strip() and l[0] not in '!#']
print(hd[:12]); col={k.lower():i for i,k in enumerate(hd)}; g=lambda *k:np.array([float(r[next(col[x] for x in k if x in col)]) for r in D])
a,e,inc,Om,w=g('a'),g('e'),np.radians(g('inc','i')),np.radians(g('omega','node')),np.radians(g('argperi')); n0=len(a)
P=np.stack([np.cos(Om)*np.cos(w)-np.sin(Om)*np.sin(w)*np.cos(inc),np.sin(Om)*np.cos(w)+np.cos(Om)*np.sin(w)*np.cos(inc),np.sin(w)*np.sin(inc)],1)
Q=np.stack([-np.cos(Om)*np.sin(w)-np.sin(Om)*np.cos(w)*np.cos(inc),-np.sin(Om)*np.sin(w)+np.cos(Om)*np.cos(w)*np.cos(inc),np.cos(w)*np.sin(inc)],1)
rng=np.random.default_rng(5)
def xyz(j,M):
    M=(M+np.pi)%(2*np.pi)-np.pi; E=M+e[j]*np.sin(M)
    for _ in range(25): E=E-np.clip((E-e[j]*np.sin(E)-M)/(1-e[j]*np.cos(E)),-.7,.7)
    return (a[j]*(np.cos(E)-e[j]))[:,None]*P[j]+(a[j]*np.sqrt(1-e[j]**2)*np.sin(E))[:,None]*Q[j]
lgN=lambda h:np.interp(h,[15,17.75,22,25,28],[1.75,2.97,4.41,5.60,7.10])   # debiased population, cumulative (rounded from the literature, good to a factor of about 1.5)
bins=[(17,19),(19,20),(20,21),(21,22),(22,23),(23,24),(24,25),(25,26),(26,27),(27,28)]; Ttot=366; ss=c.EPOCH['2022.0-2026.98'][1]
tot={s:0 for s in ss}; tot['all']=0; print('H bin   true pop   known 2023   predicted/yr   found/yr 2023-2025   ratio')
rat=[]
for lo,hi in bins:
    m=int(float(sys.argv[1])*(1 if hi<=23 else 3)); j=rng.integers(0,n0,m); N1,N2=10**lgN(lo),10**lgN(hi); h=np.log10(N1+rng.random(m)*(N2-N1)); h=np.interp(h,lgN(np.linspace(lo,hi,50)),np.linspace(lo,hi,50))
    M0=rng.random(m)*2*np.pi; nn=np.sqrt(c.GM/a[j]**3); L={s:np.zeros(m) for s in ss}; Ld=np.zeros(m)
    for d in range(0,Ttot):
        t=60000.+d; X=xyz(j,M0+nn*d); ra,de,r,De,ph,el=c.sky(X,np.full(m,t)); V=h+c.light(r,De,ph,False); k=np.nonzero((V<22.5)&(el>55))[0]
        if len(k)==0: continue
        X2=xyz(j[k],(M0+nn*(d+.05))[k]); ra2,de2=c.sky(X2,np.full(len(k),t+.05))[:2]; rt=c.rate(ra[k],de[k],ra2,de2,.05); b=c.glat(ra[k],de[k]); moon=np.full(len(k),(d%29.53)<8)
        for s in ss: Ld[k]+=np.log1p(-c.hazard(s,V[k],de[k],el[k],b,rt,moon,'det'))
        for s in ss: L[s][k]+=np.log1p(-c.hazard(s,V[k],de[k],el[k],b,rt,moon))
    kn=((H>=lo)&(H<hi)&(Y<2023)).sum(); pop=N2-N1; unk=max(0,1-kn/pop); f=pop*unk/m; pa=1-np.exp(sum(L[s] for s in ss)); pred=f*pa.sum(); act=((H>=lo)&(H<hi)&(Y>=2023)&(Y<=2025)).sum()/3
    # share of each survey in the finds: by hazard
    tL=sum(L[s] for s in ss); 
    for s in ss: tot[s]+=f*np.sum(np.where(tL<0,L[s]/np.minimum(tL,-1e-300),0)*pa)
    tot['all']+=pred; rat.append(pred/act); pd=f*np.sum(1-np.exp(Ld)); print('%2d-%2d %10.0f %8d %12.0f %12.0f %14.2f   with plain point filter %.2f  (%d sim. finds)'%(lo,hi,pop,kn,pred,act,pred/act,pd/act,(pa>.5).sum()),flush=True)
print('by survey, predicted new per year:',{s:round(float(x)) for s,x in tot.items()}); print('real, CNEOS mean 2023-2025: Catalina 1019, Pan-STARRS 1255, ATLAS 152 (first finder only)')
