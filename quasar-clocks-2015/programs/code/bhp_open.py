"""Run once, after C1-C5 are written into the log: single survivors, chance numbers, next maxima, plots."""
import sys,json,numpy as np; sys.path.insert(0,'code'); USE=sys.argv[1] if len(sys.argv)>1 else 'GZ'; SX='' if USE=='GZ' else '_'+USE; sys.argv=['x','none']
import bhp_core as c, bhp_new as nw, bhp_eval as ev, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
rng=np.random.default_rng(9)
def collect(pre): R,X=ev.rows(pre,use=USE); return X
def good(ab,C,A,sh=0.):
    c_,s_=np.cos(sh),np.sin(sh); a=c_*ab[0]+s_*ab[1]; b=-s_*ab[0]+c_*ab[1]; v=c_*c_*C[0,0]+s_*s_*C[1,1]+2*c_*s_*C[0,1]; r=np.hypot(a,b)/A; return a>2*v**.5 and .4<a/A<2 and abs(np.arctan2(b,a))<2*np.pi*.15
def surv(X,shift=None):
    L=[]
    for n in ev.IDS:
        o=[X.get((n,s)) for s in(0,1)]
        if None in o: continue
        A=ev.eph(n)[2]; sh=0 if shift is None else shift[n-1]
        if all(good(x['ab'],x['C'],A,sh) for x in o): L.append(n)
    return L
out={}; XG,XQ=collect('G'),collect('Q'); both=sum(1 for n in ev.IDS if (n,0) in XG and (n,1) in XG)
S0=surv(XG); ch=[len(surv(XG,rng.uniform(0,2*np.pi,111))) for _ in range(1000)]; chq=[len(surv(XQ,rng.uniform(0,2*np.pi,111))) for _ in range(300)]
print('objects with both segments',both,'| survivors',[(n,ev.E[n]['name']) for n in S0],'| expected by chance (random phases) %.2f, 95 percent below %d; at least as many in %.3f of trials | matched quasars at true phases %d, random %.2f'%(np.mean(ch),np.percentile(ch,95),np.mean(np.array(ch)>=len(S0)),len(surv(XQ)),np.mean(chq)))
out['survivors']=S0; out['chance']=float(np.mean(ch))
B=json.load(open('data/mix_open%s.json'%SX))['lnB']; top=[int(n) for n,_ in sorted(B.items(),key=lambda x:-x[1])[:6]]; show=list(dict.fromkeys(S0+top+[63]))[:12]; fc=[]
for n in show:
    to,yo,ko=c.old(n); d=nw.load(ev.S['G15_%03d'%n]['gid'],ev.S['G15_%03d'%n]['oid'],USE); P0,tm0,A0=ev.eph(n); t=np.r_[to,d[0]]; y=np.r_[yo-np.median(yo),d[1]]; e=np.r_[np.full(len(to),.005),d[2]]; k=np.r_[ko,d[3]+10]; g=np.r_[ko,d[4]+2]; g=np.unique(g,return_inverse=True)[1]
    D,nz=c.draws(t,y,k,ev.Z[n],P0,tm0,rng,400) if False else (None,c.fitnoise(t,y,e,k,g,ev.Z[n])); L=c.chol(t,e,g,nz); T=np.ptp(t); fs=np.linspace(max(.5/T,.75/P0),1.3/P0,161); ll=[];pp=[]
    for f in fs:
        x=2*np.pi*f*(t-tm0); p,C,ch2,ld=c.gls(L,np.c_[c.offs(k),-np.cos(x),-np.sin(x)],y); ll.append(-.5*ch2-.5*ld); pp.append((p[-2:],C[-2:,-2:]))
    p0,_,ch0,ld0=c.gls(L,c.offs(k),y); w=np.exp(np.array(ll)-max(ll)); w/=w.sum(); i=rng.choice(len(fs),600,p=w); nx=[]
    for j in i: a,b=rng.multivariate_normal(*pp[j]); f=fs[j]; tmx=tm0+np.arctan2(b,a)/(2*np.pi*f); nx.append((tmx+np.ceil((61500-tmx)*f)/f,1/f,np.hypot(a,b)))
    nx=np.array(nx); pubn=tm0+np.ceil((61500-tm0)/P0)*P0; D=ev.DR[str(n)]; dn=[]
    for f,a,b in D: q=tm0+np.arctan2(b,a)/(2*np.pi*f); dn.append(q+round((pubn-q)*f)/f)
    fc.append(dict(n=n,name=ev.E[n]['name'],lnB=round(B.get(str(n),np.nan),1),P_pub=P0,next_pub=round(pubn),err_pub=round(float(np.std(dn))),P_all=round(float(np.median(nx[:,1]))),eP_all=round(float(nx[:,1].std())),A_all=round(float(np.median(nx[:,2])),3),A_pub=A0,next_all=round(float(np.median(nx[:,0]))),err_all=round(float(1.4826*np.median(abs(nx[:,0]-np.median(nx[:,0]))))),seg=[[round(float(XG[(n,s)]['ab'][q]/A0),2) for q in(0,1)]+[round(float(XG[(n,s)]['C'][0,0]**.5/A0),2)] if (n,s) in XG else None for s in(0,1)])); print(fc[-1],flush=True)
out['forecast']=fc; json.dump(out,open('data/survivors%s.json'%SX,'w'),indent=1)
fig,ax=plt.subplots(len(show),1,figsize=(11,2.1*len(show)))
for a,n in zip(ax,show):
    to,yo,ko=c.old(n); t,y,e,k,g=nw.load(ev.S['G15_%03d'%n]['gid'],ev.S['G15_%03d'%n]['oid'],USE); P,tm,A=ev.eph(n); m=ev.E[n]['m0']; T=np.arange(52600,62600,10); a.plot(T,-A*np.cos(2*np.pi*(T-tm)/P),'r-',lw=.8); a.plot(to,yo-m,'k.',ms=3)
    for u,col in zip(np.unique(k),('tab:blue','tab:orange','tab:green')): q=k==u; a.plot(t[q],y[q],'.',ms=4,color=col if u else 'tab:blue')
    a.axvline(56860,color='gray',lw=.6); a.invert_yaxis(); a.set_title('%s  P %.0f d'%(ev.E[n]['name'],P),fontsize=8)
plt.tight_layout(); plt.savefig('plots/singles%s.png'%SX,dpi=75)
R,_=ev.rows('G',use=USE); Q=c.pack(R); f2,a2=plt.subplots(1,2,figsize=(11,4.6)); RQ,_=ev.rows('Q',use=USE); 
for a,Z,tl in((a2[0],Q,'111 published candidates'),(a2[1],c.pack(RQ),'matched ordinary quasars')):
    a.scatter(Z[:,1]/Z[:,6],Z[:,2]/Z[:,6],s=60*Z[:,7],alpha=.5); a.plot(1,0,'r*',ms=16); a.plot(0,0,'k+',ms=12); a.set_xlim(-3,3); a.set_ylim(-3,3); a.set_title(tl); a.set_xlabel('part in phase / published amplitude'); a.set_ylabel('part a quarter cycle off')
plt.tight_layout(); f2.savefig('plots/phase_plane%s.png'%SX,dpi=80)
