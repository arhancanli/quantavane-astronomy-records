"""ASAS-SN, second look: each band by itself, night by night search for dips, and the tie of the two bands for TYC 3137-2851-1 camera by camera."""
import sys,json,glob,numpy as np; sys.argv=['x']; 
import importlib.util; sp=importlib.util.spec_from_file_location('a','scratch/rel/asas_ana.py'); src=open(sp.origin).read().split('OUT={}')[0]; exec(src)
RES={}
for n,edge in (('J195819',2017.25),('J085453',2017.4)):
    F={n:f'{D}{n}.csv',**{f.split('/')[-1][:-4]:f for f in sorted(glob.glob(D+f'q_{n}_*.csv'))}}; RES[n]={}
    for band in 'Vg':
        B={k:[x for x in binned(f,edge,nmin=8) if x[1].endswith('_'+band)] for k,f in F.items()}; ks=sorted({x[0] for x in B[n]}); ts={k:np.average([x[5] for x in B[n] if x[0]==k],weights=[x[4] for x in B[n] if x[0]==k]) for k in ks}
        kq=[k for k in ks if (ts[k]<(2017.7 if n=='J195819' else 2018.35) if band=='V' else (ts[k]>2022.0 if n=='J195819' else ts[k]>2022.0))]; Z={k:solve(b,kq) for k,b in B.items() if b}; Q=[k for k in Z if k!=n]; o=[]
        for k in ks:
            c=np.array([Z[q][k][1] for q in Q if k in Z[q]]); 
            if len(c)<3: continue
            m=np.median(c); rs=[100*(x-np.median(np.delete(c,i))) for i,x in enumerate(c)]; o.append((round(Z[n][k][0],2),round(100*(np.exp(Z[n][k][1]-m)-1),2),int(Z[n][k][4]),[round(float(x),1) for x in rs]))
        a=np.array([x for q in o for x in q[3]]); RES[n][band]=dict(rows=o,scatter=round(float(a.std()),2),zero='before the event' if band=='V' else 'mean of 2022 to 2026'); print('##',n,band,'zero =',RES[n][band]['zero'],'| scatter of quiet stars %.1f%%'%a.std()); print('   ',' '.join('%.2f:%+.1f'%(x[0],x[1]) for x in o))
    # nights
    for k,f in F.items():
        R=read(f); t=np.array([float(r['bjd']) for r in R]); fl=np.array([float(r['flux'] or 'nan') for r in R]); e=np.array([float(r['flux_err'] or 'nan') for r in R]); c=np.array([r['camera']+'_'+r['band'] for r in R]); v=[]
        for cc in np.unique(c):
            m=(c==cc)&np.isfinite(fl)&(e<2.5*np.nanmedian(e)); 
            if m.sum()<100: continue
            y=fl[m]/np.median(fl[m]); d=np.floor(t[m]-.5); v+=[(x,np.median(y[d==x]),(d==x).sum(),cc) for x in np.unique(d)]
        v=np.array([(a,b,n_) for a,b,n_,_ in v]); v=v[np.argsort(v[:,0])]; v=v[v[:,2]>=2]; sd=1.4826*np.median(abs(v[:,1]-np.median(v[:,1]))); w=np.floor(v[:,0]/10); g=[(np.median(v[w==x,1]),(w==x).sum(),x*10) for x in np.unique(w) if (w==x).sum()>=3]; g=np.array(g); lo=g[np.argmin(g[:,0])]; print('   nights',k,len(v),'one-night scatter %.1f%%; ten-day medians %d, scatter %.1f%%, lowest %+.1f%% (%d nights) at %.2f, highest %+.1f%%'%(100*sd,len(g),100*1.4826*np.median(abs(g[:,0]-np.median(g[:,0]))),100*(lo[0]-1),lo[1],2000+(lo[2]-2451545)/365.25,100*(g[:,0].max()-1)))
        if k!=n: RES[n]['quiet_tenday_lowest']=min(RES[n].get('quiet_tenday_lowest',0),round(100*(lo[0]-1),1)); QL.append(round(100*(lo[0]-1),1))
        if k==n: QL=[]; RES[n]['nights']=dict(n=len(v),night_scatter=round(100*sd,2),tenday_n=len(g),tenday_lowest=round(100*(lo[0]-1),1),tenday_highest=round(100*(g[:,0].max()-1),1),first=float(v[0,0]),last=float(v[-1,0]))
json.dump(RES,open('asas_bands.json','w'),indent=1)
