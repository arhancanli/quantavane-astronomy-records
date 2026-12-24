exec(open('r3.py').read()); import pickle,time; from collections import Counter,defaultdict
SUSP=len(sys.argv)>1 and sys.argv[1]=='suspect'
if SUSP: BAD=(3,18,19,22)
for k in list(ORB):
    if k not in TG: del ORB[k]
rng=np.random.default_rng(5); S={}
for k in ORB:
    if not os.path.exists(D+k+'.tsv'): continue
    U,C,f=read(k)
    if not U and not C: continue
    hot=(CAT[k]['teff']>7000) or (f['vsini']>60); S[k]=dict(U=U,C=C,hot=hot,vs=f['vsini'],ty='SB2' if ORB[k]['ty']=='SB2' else 'SB1')
def mc(t,dt,o,n=300,which=1,seed=0):
    r=np.random.default_rng(seed); Q=o['q'][None]+o['e'][None]*r.normal(size=(n,7)); Q[:,2]=np.clip(Q[:,2],0,.95); return np.array([kep(t+dt*r.normal(size=len(t)),q,0.,which) for q in Q]).std(0)
for k,s in S.items():
    if not s['U']: continue
    s['sv']=np.array([u[0] for u in s['U']]); s['t'],s['v'],s['e'],s['dt'],s['sn']=[np.array([u[i] for u in s['U']],float) for i in range(1,6)]
    fl=np.array([FL[x][int(s['hot'])] for x in s['sv']]); s['s0']=np.hypot(s['e'],fl)
    s['s']=np.hypot(s['s0'],mc(s['t'],s['dt'],ORB[k]))
# zero points, one vote per star
Z=defaultdict(list)
for k,s in S.items():
    if s['U'] and s['ty']=='SB1':
        d=s['v']-kep(s['t'],ORB[k]['q'])
        for x in set(s['sv']): Z[(x,s['hot'])].append(np.median(d[s['sv']==x])); Z[(x,None)].append(np.median(d[s['sv']==x]))
zero=lambda x,h: float(np.median(Z[(x,h)])) if len(Z[(x,h)])>=8 else float(np.median(Z[(x,None)])) if Z[(x,None)] else 0.
print('zero points (stars):',{(x,h):(round(float(np.median(v)),1),len(v)) for (x,h),v in sorted(Z.items(),key=str)})
for s in S.values():
    if s['U']: s['y']=s['v']-np.array([zero(x,s['hot']) for x in s['sv']])
SG=(2.,4.)
def X(d,s,sg):
    w=1/s**2; c=(d*w).sum(-1)/(w.sum(-1)+(0 if sg is None else 1/sg**2)); return ((d-c[...,None])**2*w).sum(-1)+(0 if sg is None else c**2/sg**2),c
H=np.arange(1000)/1000.
def evalu(s,o,sig,sb2=False,sg='std'):
    """X at the Gaia clock, centre shift, p over shifts"""
    sg=SG[int(s['hot'])] if sg=='std' else sg; t,y=s['t'],s['y']; P1=np.array([kep(t,o['q'],h) for h in H])
    if not sb2: x,c=X(y-P1,sig,sg); return x[0],c[0],(x<=x[0]+1e-9).mean(),1.
    P2=np.array([kep(t,o['q'],h,2) for h in H]); A=np.linspace(0,1,21); xs=np.array([X(y-(a*P1+(1-a)*P2),sig,sg)[0] for a in A]); x=xs.min(0); a=A[xs[:,0].argmin()]; c=X(y-(a*P1+(1-a)*P2)[:1],sig,sg)[1][0]; return x[0],c,(x<=x[0]+1e-9).mean(),a
def verdict(s,o,sig,sb2=False):
    n=len(s['t']); x,c,p,a=evalu(s,o,sig,sb2); q=CH.sf(x,max(n-(1 if sb2 else 0),1)); pr=kep(s['t'],o['q']); span=np.ptp(pr)/np.median(sig) if n>1 else 0.; r=dict(n=n,X=x,q=q,p=p,c=c,a=a,span=span,xf=np.nan,pf=np.nan)
    if sb2:
        if q>=.01 and p<=.02 and n>=3 and span>=3: return 'FOLLOWS',r
        v2=kep(s['t'],o['q'],0,2); lo,hi=np.minimum(pr,v2),np.maximum(pr,v2); out=np.maximum(np.maximum(lo-s['y'],s['y']-hi),0)/np.hypot(sig,SG[int(s['hot'])]); r['out']=out; qo=CH.sf((out**2).sum(),n)
        return ('AGAINST' if (out>3).sum()>=2 and qo<.001 else 'DOUBT' if qo<.001 else 'SAYS NOTHING'),r
    if n>=3: r['xf'],r['cf'],r['pf'],_=evalu(s,o,sig,False,None)
    if q>=.01 and p<=.02 and n>=2 and span>=3: return 'FOLLOWS',r
    if n>=3 and q<.01 and CH.sf(r['xf'],n-1)>=.01 and r['pf']<=.02 and span>=3: return 'FOLLOWS, CENTRE MOVED',r
    if q<.001: return ('AGAINST' if n>=2 else 'DOUBT'),r
    if q>=.01 and p<=.10: return 'LEANS',r
    return 'SAYS NOTHING',r
if __name__=='__main__':
    R={}
    for k,s in S.items():
        if not s['U']: R[k]=('SAYS NOTHING',dict(n=0,why='all nights cut: '+', '.join(sorted(set(c[0]+' '+c[3] for c in s['C']))))); continue
        R[k]=verdict(s,ORB[k],s['s'],s['ty']=='SB2')
    cnt={g:Counter(R[k][0] for k in R if S[k]['ty']==g) for g in('SB1','SB2')}; print('stars with any velocity',len(S),'with usable nights',sum(bool(s['U']) for s in S.values()),'usable nights',sum(len(s['U']) for s in S.values()),'cut',Counter(c[3].split(' by')[0] for s in S.values() for c in s['C'])); print(cnt)
    print('usable nights per survey',Counter(u[0] for s in S.values() for u in s['U']))
    for L in('195','61'): print(L,Counter(R[k][0] for k in R if CAT[k]['lst']==L))
    for v in('AGAINST','DOUBT','FOLLOWS','FOLLOWS, CENTRE MOVED'):
        print('--',v)
        for k in R:
            if R[k][0]!=v: continue
            r=R[k][1]; print('  %-9s %-28s %s %s n %2d X %.1f q %.1e p %.3f span %.1f centre %+.1f a %.2f | P %.2f K %.0f'%(CAT[k]['tic'],CAT[k]['name'][:28],CAT[k]['lst'],S[k]['ty']+(' hot' if S[k]['hot'] else ''),r['n'],r['X'],r['q'],r['p'],r['span'],r['c'],r['a'],ORB[k]['q'][0],ORB[k]['q'][4]))
    pickle.dump(dict(S=S,R=R,Z=dict(Z)),open('main%s.pkl'%('_suspect' if SUSP else ''),'wb'))
    N1={'TIC 310782830','TIC 233728101','TIC 368638883','TIC 160809775','TIC 160859192','TIC 97400184','TIC 283424572'}
    print('== the seven and the two, night by night')
    for k in S:
        nm='TIC '+str(CAT[k]['tic'])
        if nm in N1 or 'HD 276314' in CAT[k]['name'] or 'HD 17127' in CAT[k]['name']:
            o=ORB[k]; print(nm,CAT[k]['name'],R[k][0],'teff %.0f vsini %.0f %s gof %.1f flags %s'%(CAT[k]['teff'],S[k]['vs'],S[k]['ty'],o['gof'],o['flags']))
            for i,u in enumerate(S[k]['U']): print('     use %-6s JD %.3f phase %.3f v-zero %.1f +-%.1f pred1 %.1f pred2 %.1f sn %.0f'%(u[0],u[1],((u[1]-o['q'][1])/o['q'][0])%1,S[k]['y'][i],S[k]['s'][i],kep(np.array([u[1]]),o['q'])[0],kep(np.array([u[1]]),o['q'],0,2)[0],u[5]))
            for c in S[k]['C']: print('     cut %-6s JD %.3f v %.1f pred1 %.1f : %s'%(c[0],c[1],c[2],kep(np.array([c[1]]),o['q'])[0],c[3]))
