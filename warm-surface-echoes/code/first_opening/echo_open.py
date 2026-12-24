# opens data/sealed once. prints and saves every number named in RULE.md
import sys; sys.argv=['x','none']; exec(open(__file__.replace('echo_open','echo_search')).read().replace("__name__=='__main__'","False"))
from scipy.stats import chi2
NM=names_ok(); P={n:np.load(E+f'data/prep/{n}.npz') for n in NM}; BG={};
def bg(n,fam):
    if (n,fam) not in BG: BG[n,fam]=P[n]['B_'+fam][good(n,fam,P[n])]
    return BG[n,fam]
Z={n:np.load(E+f'data/sealed/{n}.npz') for n in NM}; rho={n:json.loads(str(P[n]['rho'])) for n in NM}; res={}
def bayes(fam,names,src,Amax): # posterior for a flat prior; src(n) gives |z| rows
    A=np.linspace(0,Amax,201); L=sum(np.array([lnL(src(n),rho[n][fam],pt(P[n],fam),a) for a in A]) for n in names); L=L.reshape(201,-1); p=np.exp(L-L.max(0)); c=np.cumsum(p,0); return np.array([np.interp(.9,c[:,j]/c[-1,j],A) for j in range(L.shape[1])]),A[L.argmax(0)],L.max(0)
AM={'int+':1.,'int-':1.,'ext+':8.,'R':.5,'copy':.5,'ada':.3}
loud=[(n,round(float(abs(Z[n]['copy']).max()),2)) for n in NM if abs(Z[n]['copy']).max()>=6]; print('event windows that break the noise rule (look at them first):',loud)
if loud and 'go' not in sys.argv: print('RESULT stopped by the noise rule'); sys.exit()
for fam in ('int+','int-','ext+','R','copy'):
    T0,Ti,S0,Si,_=calc(fam,1500); on={n:float(lnL(Z[n][fam],rho[n][fam],pt(P[n],fam),A1[fam])) for n in NM}; To=sum(on.values()); ul=ulim(To,Ti,GR[fam]); u=np.array([ulim(t,Ti,GR[fam]) for t in T0[:600]]); b,ml,mx=bayes(fam,NM,lambda n:Z[n][fam],AM[fam]); nb=250; rg=np.random.default_rng(4); bb,_,_=bayes(fam,NM,lambda n:bg(n,fam)[rg.integers(len(bg(n,fam)),size=nb)],AM[fam])
    pe={n:float(np.mean(lnL(bg(n,fam),rho[n][fam],pt(P[n],fam),A1[fam]*2)>=lnL(Z[n][fam],rho[n][fam],pt(P[n],fam),A1[fam]*2))) for n in NM}
    no=[n for n in NM if 'GW250114' not in n]; b2,_,_=bayes(fam,no,lambda n:Z[n][fam],AM[fam]); b1,_,_=bayes(fam,[n for n in NM if 'GW250114' in n],lambda n:Z[n][fam],AM[fam])
    res[fam]=dict(events=len(NM),p=float(np.mean(T0>=To)),UL90=ul,expected=[float(x) for x in np.percentile(u,[16,50,84])],bayes=float(b[0]),bayes_expected=[float(x) for x in np.percentile(bb,[16,50,84])],best=float(ml[0]),bayes_G114=float(b1[0]),bayes_without_G114=float(b2[0]),pe=pe)
    print('%-5s p %.3f | UL90 %.3f expected %.3f (%.3f-%.3f) | Bayes %.3f expected %.3f (%.3f-%.3f), best fit %.3f, GW250114 alone %.3f, without it %.3f | lowest p: %s'%(fam,res[fam]['p'],ul,*[res[fam]['expected'][i] for i in (1,0,2)],b[0],*[res[fam]['bayes_expected'][i] for i in (1,0,2)],ml[0],b1[0],b2[0],', '.join('%s %.4f'%(n[:15],pe[n]) for n in sorted(pe,key=pe.get)[:3])),flush=True)
# 2016 template
def ada(names,tag,amp=.1):
    rg=np.random.default_rng(9); N=1500; T0=np.zeros(N); T1=np.zeros(N); To=0
    for n in names:
        B=bg(n,'ada'); r=rho[n]['ada']; p=pt(P[n],'ada'); a=A1['ada'] if len(names)>1 else .05; T0+=lnL(B[rg.integers(len(B),size=N)],r,p,a); To+=float(lnL(Z[n]['ada'],r,p,a)); z=B[rg.integers(len(B),size=N)].copy(); k=rg.choice(len(p),p=p,size=N); z[np.arange(N),k]+=amp*r*np.exp(2j*np.pi*rg.random(N)); T1+=lnL(z,r,p,a)
    b,ml,mx=bayes('ada',names,lambda n:Z[n]['ada'],AM['ada']); res['2016 '+tag]=dict(events=len(names),p=float(np.mean(T0>=To)),p_if_claim=float(np.mean(T1<=To)),bayes=float(b[0]),best=float(ml[0]),loudness_of_claim=amp*float(np.sqrt(sum(rho[n]['ada']**2 for n in names)))); print('2016 template, %-22s'%tag,{k:round(v,4) for k,v in res['2016 '+tag].items()},flush=True)
ada([n for n in NM if n=='GW150914'],'GW150914'); ada([n for n in NM if n=='GW250114_082203'],'GW250114'); ada([n for n in NM if n!='GW150914'],'events after 2017')
# template-free
pf={n:float(np.mean(P[n]['B_free']>=Z[n]['free'][0])) for n in NM if 'free' in Z[n].files}; v=np.maximum(list(pf.values()),1/NB); res['free']=dict(events=len(pf),p_fisher=float(chi2.sf(-2*np.log(v).sum(),2*len(v))),lowest=sorted(pf.items(),key=lambda x:x[1])[:4]); print('template-free',res['free'])
# flat reflectivity, one common depth for all events: delay = x * Planck delay
xs=np.linspace(.17,1.08,92); A=np.linspace(0,.4,161)
def deep(names,rows):
    LL=0
    for n in names:
        d0=float(P[n]['dt0']); st=float(P[n]['st']); z=rows(n); z=z[None] if z.ndim==1 else z; r=rho[n]['R']; out=np.zeros((len(xs),len(A),len(z)))
        for i,x in enumerate(xs):
            h=max(int(1.6*st*x*d0*FS/2),1); c=int(x*d0*FS/2); q=np.abs(z[:,max(c-h,0):c+h+1]); y=A[:,None,None]*r*q[None]; o=np.log(i0e(y))+y-(A[:,None,None]*r)**2/2; m=o.max(-1); out[i]=np.log(np.exp(o-m[...,None]).mean(-1))+m
        LL=LL+out
    m=LL.max((0,1)); pA=np.exp(LL-m).mean(0); c=np.cumsum(pA,0); u=[float(np.interp(.9,c[:,j]/c[-1,j],A)) for j in range(c.shape[1])]; k=np.unravel_index(LL[...,0].argmax(),LL.shape[:2]); return np.array(u),m,(float(xs[k[0]]),float(A[k[1]]))
rg=np.random.default_rng(12)
for tag,ns in (('GW250114 alone',[n for n in NM if 'GW250114' in n]),('all',NM)):
    u,m,k=deep(ns,lambda n:Z[n]['deep']); e,me,_=deep(ns,lambda n:bg(n,'deep')[rg.integers(len(bg(n,'deep')),size=60)]); res['R all depths, '+tag]=dict(bayes=float(u[0]),expected=[float(x) for x in np.percentile(e,[16,50,84])],p=float(np.mean(me>=m[0])),best_depth_and_R=k); print('R, all depths,',tag,res['R all depths, '+tag],flush=True)
json.dump(res,open(E+'data/result.json','w'),indent=1); print('RESULT opened, events',len(NM))
