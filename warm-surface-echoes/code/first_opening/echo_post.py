# after opening: conservative CLs limits (weaker than the frozen limit, so nothing is gained by the change), unit check, subsets
import sys; sys.argv=['x','none']; exec(open(__file__.replace('echo_post','echo_search')).read().replace("__name__=='__main__'","False"))
import csv; NM=names_ok(); P={n:np.load(E+f'data/prep/{n}.npz') for n in NM}; Z={n:np.load(E+f'data/sealed/{n}.npz') for n in NM}; rho={n:json.loads(str(P[n]['rho'])) for n in NM}; out={}; N=4000
grid={'int+':np.arange(.02,.31,.02),'int-':np.arange(.02,.31,.02),'ext+':np.arange(.3,4.,.3),'R':np.arange(.01,.16,.01)}
riv={r['event']:float(r['rho_pred_int']) for r in csv.DictReader(open(E+'data/rival/x17/results/v17_by_event.csv')) if r['sign']=='+' and r['excluded']=='False'}; com=[n for n in NM if n in riv]; w=np.array([riv[n]**4 for n in com]); q=np.array([rho[n]['int+']/riv[n] for n in com]); out['unit']=float((q*w).sum()/w.sum()); print('unit check on %d common events: my loudness of a full echo / theirs: weighted mean %.2f, median %.2f'%(len(com),out['unit'],np.median(q)))
def go(fam,names,tag):
    rg=np.random.default_rng(31); gr=grid[fam]; T0=np.zeros(N); Ti=np.zeros((len(gr),N)); To=0
    for n in names:
        B=P[n]['B_'+fam][good(n,fam,P[n])]; r=rho[n][fam]; p=pt(P[n],fam); V=P[n]['V_'+fam]; To+=float(lnL(Z[n][fam],r,p,A1[fam])); T0+=lnL(B[rg.integers(len(B),size=N)],r,p,A1[fam])
        for i,a in enumerate(gr): Ti[i]+=lnL(B[rg.integers(len(B),size=N)]+a*np.exp(2j*np.pi*rg.random(N))[:,None]*V[rg.integers(NV,size=N)],r,p,A1[fam])
    f=lambda t:(lambda c:float(np.interp(-.1,-np.minimum.accumulate(c),np.r_[0,gr])))(np.r_[1,(Ti<=t).mean(1)/max((T0<=t).mean(),1e-9)]); fr=lambda t:float(np.interp(-.1,-np.minimum.accumulate(np.r_[1,(Ti<=t).mean(1)]),np.r_[0,gr])) if (T0<=t).mean()>.1 else 0.
    ex=np.percentile([f(t) for t in T0[:500]],[16,50,84]); u=f(To); out[f'{fam} {tag}']=dict(n=len(names),p=float(np.mean(T0>=To)),CLs90=u,raw90=fr(To),expected_CLs=[float(x) for x in ex]); print('%-5s %-26s n %2d p %.3f CLs limit 90%% %.3f | expected %.3f (%.3f-%.3f) | raw %.3f'%(fam,tag,len(names),np.mean(T0>=To),u,ex[1],ex[0],ex[2],fr(To)),flush=True)
nog=[n for n in NM if 'GW250114' not in n]; new=[n for n in NM if EV[n]['gps']>1422e6]
for fam in ('int+','int-','ext+','R'): go(fam,NM,'all')
go('int+',nog,'without GW250114'); go('int-',nog,'without GW250114'); go('int+',[n for n in NM if 'GW250114' in n],'GW250114 alone'); go('int-',[n for n in NM if 'GW250114' in n],'GW250114 alone'); go('int+',new,'after January 2025'); go('int+',[n for n in NM if n not in('GW250830_032709','GW230914_111401')],'without the two oddest')
json.dump(out,open(E+'data/post.json','w'),indent=1); print('RESULT post done')
