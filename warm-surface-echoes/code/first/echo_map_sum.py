"""Adds the 42 events. python echo_map_sum.py marks  (marks of RULE_MAP.md, noise and simulations only)
 python echo_map_sum.py open   (reads map/sealed: limits, chances, map/limits.csv, map/result.json)"""
import sys,os,json,glob,numpy as np
from scipy.stats import kstest
from importlib import util
_p=os.path.join(os.path.dirname(os.path.abspath(__file__)),'echo_map.py'); _s=util.spec_from_file_location('echo_map',_p); M=util.module_from_spec(_s); _s.loader.exec_module(M); W=M.W; KG=M.KG; AG=M.AG; AF=M.AF; NT=4000; LP=1.616255e-35
INFO={n:json.load(open(W+f'out/{n}.json')) for n in M.EV if os.path.exists(W+f'out/{n}.json')}; NM=[n for n in INFO if INFO[n]['snr']>=8 and INFO[n]['good']>=.8]
IDX={n:np.random.default_rng(1000+i).integers(M.NB,size=NT) for i,n in enumerate(M.EV)}; ID2={n:np.random.default_rng(9000+i).integers(M.NB,size=NT) for i,n in enumerate(M.EV)}
def stack(fam,names,idx=IDX): # artificial catalogues: depths x sizes x NT
    T=0
    for n in names: L=np.load(W+f'out/{n}.npz')[fam]; T=T+L[:,:,idx[n]]
    return T
def cls(Td,t,plain=False): # Td: sizes x catalogues at one depth; limits for an array of observed values t
    s=np.sort(Td,1); t=np.atleast_1d(t); c=np.array([np.searchsorted(x,t,side='right') for x in s])/Td.shape[1]; r=(c if plain else c/np.maximum(c[0],1e-9)); r=np.minimum.accumulate(np.vstack([np.ones(len(t))*(1 if not plain else np.maximum(c[0],1e-9)),r[1:]]),0); o=np.full(len(t),np.inf)
    for j in range(len(t)):
        v=r[:,j]
        if plain and v[0]<=.1: o[j]=0.; continue
        i=np.nonzero(v<=.1)[0]
        if len(i): i=i[0]; a,b=np.log(max(v[i-1],1e-4)),np.log(max(v[i],1e-4)); o[j]=AG[i-1]+(AG[i]-AG[i-1])*(a-np.log(.1))/(a-b)
    return o
def marks():
    ok=True; sc=np.array([INFO[n]['scatter'] for n in NM]); r=np.array([INFO[n]['rho']['int+'] for n in NM]); g=.95<=np.average(sc,weights=r**2)<=1.05 and (abs(sc-1)<=.1).all(); ok&=g; print('events',len(NM),'left out',[(n,round(INFO[n]['good'],2)) for n in INFO if n not in NM],'| N1 scatter weighted %.3f, single %.2f to %.2f: %s'%(np.average(sc,weights=r**2),sc.min(),sc.max(),'PASS' if g else 'FAIL'))
    print('loudness of a full echo, all events: %.1f; spins and masses from posterior samples: %d of %d'%(np.sqrt((r**2).sum()),sum(INFO[n]['src']=='samples' for n in NM),len(NM)))
    B=[(-13,-5),(-4.5,4.5),(5,13),(13.5,24),(24.5,35)]; F=sorted(glob.glob(W+'sim/*_g.npz'))
    for fam in ('int+','int-'):
        for lo,hi in B:
            j=np.nonzero((KG>=lo)&(KG<=hi))[0]; p=[]
            for fn in F: z=np.load(fn); p.append(np.mean(z['bg_'+fam][j].max(0)>=z['on_'+fam][j,0].max()))
            p=np.array(p); q=kstest(p,'uniform')[1]; g=q>.005; ok&=g; print('N2 relativity only, %s, 10^%g to 10^%g Planck lengths: n %d median p %.2f, below 0.1: %.2f, KS %.3f %s'%(fam,lo,hi,len(p),np.median(p),np.mean(p<.1),q,'PASS' if g else 'FAIL'))
    for fam in ('int+','int-'):
        T=stack(fam,NM); U=stack(fam,NM,ID2)
        for k in (-13,0,13,25,35):
            i=int(np.argmin(abs(KG-k))); c=[(AG[a],np.mean(cls(T[i],U[i,a,:1500])>=AG[a])) for a in (4,5,7,8)]; g=min(x[1] for x in c)>=.88; ok&=g; print('N3 coverage %s k=%d: '%(fam,k)+', '.join('%.2f: %.3f'%x for x in c),'PASS' if g else 'FAIL')
        i=slice(0,len(KG)); q=np.array([np.percentile(cls(T[i_],T[i_,0,:500]),[16,50,84]) for i_ in range(len(T))]); print('EXPECTED %s: k=0 %.3f (%.3f-%.3f); main range %.3f to %.3f; wide %.3f to %.3f; time free 15%% %.3f; depth free in each event %.3f'%(fam,q[26,1],q[26,0],q[26,2],q[:53,1].min(),q[:53,1].max(),q[53:97,1].min(),q[53:97,1].max(),q[97,1],q[98,1]),flush=True)
    D={}
    for fn in glob.glob(W+'sim/*_e.npz'): z=np.load(fn); i=int(np.argmin(abs(KG-float(z['depth'])))); D.setdefault(float(z['depth']),[]).append(AF[z['on_int+'][i,1:].argmax()]/float(z['A']))
    for k in sorted(D): g=.85<=np.median(D[k])<=1.15; ok&=g; print('N4 echo of 0.3 in raw strain, k=%g: n %d median found/true %.2f (68%%: %.2f-%.2f) %s'%(k,len(D[k]),np.median(D[k]),*np.percentile(D[k],[16,84]),'PASS' if g else 'FAIL'))
    print('RESULT marks','ALL PASS' if ok else 'SOME FAIL')
def opened():
    S={n:np.load(W+f'sealed/{n}.npz') for n in NM}; loud=[(n,round(float(S[n]['peak']),2)) for n in NM if S[n]['peak']>=6]; print('event windows with a burst (plain peak >= 6):',loud); res=dict(events=len(NM),bursts=loud); cols={}; lp={}; lt={}
    if loud and 'go' not in sys.argv: print('RESULT stopped: look at these first'); return
    main=np.arange(53); wide=np.arange(97); no=[n for n in NM if 'GW250114' not in n]; g1=[n for n in NM if 'GW250114' in n]
    for fam in M.FAM:
        T=stack(fam,NM); ob=sum(S[n][fam][:,0] for n in NM); u=M.UNIT[fam]; nd=len(T); L=np.array([cls(T[i],ob[i])[0] for i in range(nd)])*u; q=np.array([np.percentile(cls(T[i],T[i,0,:600]),[16,50,84]) for i in range(nd)])*u; p=(T[:,0]>=ob[:,None]).mean(1); like=sum(S[n][fam][:,1:] for n in NM); best=AF[like.argmax(1)]*u; o=dict(limit=L.tolist(),exp16=q[:,0].tolist(),exp=q[:,1].tolist(),exp84=q[:,2].tolist(),chance=p.tolist(),best=best.tolist()); lp[fam]=p
        if fam in('int+','int-'):
            r=(-T[:,0]).argsort(1).argsort(1)/NT; lt[fam]=r   # chance of each catalogue among the others
            for nm,sub in (('without GW250114',no),('GW250114 alone',g1)): t2=stack(fam,sub); o2=sum(S[n][fam][:,0] for n in sub); o[nm]=[float(cls(t2[i],o2[i])[0]) for i in range(nd)]; o[nm+' exp']=[float(np.median(cls(t2[i],t2[i,0,:300]))) for i in range(nd)]
            ten='GW250114_082203 GW240920_124024 GW230814_230901 GW250207_115645 GW231226_101520 GW241127_061008 GW240621_195059 GW240615_113620 GW250813_021200 GW241225_082815'.split(); t2=stack(fam,ten); o2=sum(S[n][fam][:,0] for n in ten); o['ten']={str(k):[float(cls(t2[i],o2[i])[0]),float(np.median(cls(t2[i],t2[i,0,:400])))] for k in (-10,0,10,20,30) for i in [int(np.argmin(abs(KG-k)))]}
            o['plain15']=float(cls(T[97],ob[97],True)[0]); o['plain15 exp']=float(np.median(cls(T[97],T[97,0,:600],True))); o['plain0']=float(cls(T[26],ob[26],True)[0])
            pe={n:float(np.mean(np.load(W+f'out/{n}.npz')[fam][26,0]>=S[n][fam][26,0])) for n in NM}; o['events']=pe
        res[fam]=o; i=int(L[main].argmax()) if nd>1 else 0; print('%-5s k=0: limit %.3f expected %.3f (%.3f-%.3f) chance %.2f'%((fam,)+((L[26],q[26,1],q[26,0],q[26,2],p[26]) if nd>1 else (L[0],q[0,1],q[0,0],q[0,2],p[0])))+('' if nd==1 else ' | main range: weakest limit %.3f at k=%g, median %.3f, expected median %.3f; wide range: weakest %.3f at k=%g'%(L[main].max(),KG[i],np.median(L[main]),np.median(q[main,1]),L[53:97].max(),KG[53+L[53:97].argmax()]))+('' if nd<99 else ' | time free 15%%: CLs %.3f expected %.3f, plain %.3f expected %.3f | depth free in each event %.3f expected %.3f (%.3f-%.3f)'%(L[97],q[97,1],o['plain15'],o['plain15 exp'],L[98],q[98,1],q[98,0],q[98,2])),flush=True)
        if nd>1: cols[fam]=(L[wide],q[wide],p[wide])
    for nm,j in (('main',main),('wide',wide)):
        a=min(lp['int+'][j].min(),lp['int-'][j].min()); b=np.minimum(lt['int+'][j].min(0),lt['int-'][j].min(0)); f='int+' if lp['int+'][j].min()<=lp['int-'][j].min() else 'int-'; res['scan '+nm]=dict(lowest=float(a),sign=f,k=float(KG[j][lp[f][j].argmin()]),global_chance=float(np.mean(b<=a))); print('scan,',nm,'range:',res['scan '+nm])
    r=res; r['loudness_full_echo']=float(np.sqrt(sum(INFO[n]['rho']['int+']**2 for n in NM))); r['one_detector']=[n for n in NM if len(INFO[n]['dets'])<2]; r['depths']=KG.tolist(); ok=all(r[f]['limit'][98]<.4 and r[f]['exp'][98]<.4 and max(r[f]['limit'][:53])<.4 for f in ('int+','int-')); r['record_condition']=bool(ok); json.dump(r,open(W+'result.json','w'))
    with open(W+'limits.csv','w') as fh:
        fh.write('log10_distance_in_planck_lengths,distance_m,'+','.join(f'{a}_{b}' for a in ('inside_plus','inside_minus','outside_plus','flat') for b in ('limit90','noise16','noise50','noise84','chance'))+'\n')
        for i,k in enumerate(KG): fh.write('%.1f,%.3e,'%(k,LP*10**k)+','.join('%.4f,%.4f,%.4f,%.4f,%.4f'%(cols[f][0][i],*cols[f][1][i],cols[f][2][i]) for f in ('int+','int-','ext+','R'))+'\n')
    print('RESULT opened, events',len(NM),'record condition',ok)
if __name__=='__main__': (marks if sys.argv[1]=='marks' else opened)()
