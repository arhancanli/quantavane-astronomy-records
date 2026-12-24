"""T CrB forecasts: variations V2, V3, controls of score 2, sort C table, list of what the next eruption decides."""
import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import tcrb_base as B, tcrb_score as S, numpy as np
from scipy import stats
T0=S.D['T CrB']['last']; old=S.D['T CrB']['old']
def tab(name,O):
    iv=[79.74]; M={'A':B.Pred(iv,O),'B':B.Pred(iv+[78.39],O),'C':B.Pred(iv+[78.39,570.08/7],O,[1,1,7])}; pw=dict(A=.5,B=.25,C=.25); s={k:m.sf(S.TODAY-T0)[0] for k,m in M.items()}; tot=sum(pw[k]*s[k] for k in M)
    P=lambda k,t:1-M[k].sf(t-T0)[0]/s[k]; print('%-34s'%name,*['by %d: A %.3f C %.3f mix %.3f |'%(t,P('A',t),P('C',t),sum(pw[k]*s[k]/tot*P(k,t) for k in M)) for t in (2028,2030,2032)],'scatter A %.2f C %.2f'%(M['A'].scatter()[0],M['C'].scatter()[0])); return M,s,tot,pw
O=S.others('T CrB'); M,s,tot,pw=tab('main',O); tab('V1 Galactic only',S.others('T CrB',9999,S.GAL))
i=[S.clean(S.D,x) for x in ('T Pyx','RS Oph','V3890 Sgr','M31N2008-12a','M31N2017-01e','LMC1968-12a')]
u=[43.0,10.8,19.3,8.9,23.7,10.4,7.9,11.8,10.92,12.35]; tab('V2 long intervals undivided',i+[u,[23.9,59.1]])
kn,ks=B.N.copy(),B.S.copy(); sel=B.N>55; B.N,B.S=kn[sel],ks[sel]; tab('V3 one scatter for all stars',O); B.N,B.S=kn,ks
for x in S.GAL+S.FAST: tab('without '+x,[S.clean(S.D,y) for y in S.GAL+S.FAST if y!=x])
print('\n## score 2, control and leave one out (added later)')
R=[x for x in S.rows() if x['tier']=='P' and x['sort'] in 'EW']; bl=[S.bits(x)[1] for x in R]; cl=[x['cluster'] for x in R]; C=sorted(set(cl)); m={c:np.mean([b for b,k in zip(bl,cl) if k==c]) for c in C}
print('sum %.2f'%sum(m.values()),'without one:',{c:round(sum(m.values())-m[c],1) for c in C}); fin=[c for c in C if not c.endswith('next')]; print('finished cases only: %.2f over %d clusters'%(sum(m[c] for c in fin),len(fin)))
rng=np.random.default_rng(3); RE=[x for x in R if x['sort']=='E']; wt={c:1/sum(x['cluster']==c for x in RE) for c in C if any(x['cluster']==c for x in RE)}; obs=sum(wt[x['cluster']]*S.bits(x)[1] for x in RE); print('sort E alone: sum %.2f over %d clusters'%(obs,len(wt)))
# honest: the truth is drawn from the forecast itself (cut at issue date); T CrB style silence kept as lower limit
pre=[]
for x in RE:
    P=S.pred(x['star'],x['issue']); l=x['last']; s0=P.sf(x['issue']-l)[0]; a=stats.norm.cdf((x['issue']-x['centre'])/x['err']); t=x['centre']+x['err']*stats.norm.ppf(a+(1-a)*rng.random(400)); t=np.maximum(t,x['issue']+1e-4)
    lp,ls=S.lcut(x['centre'],x['err'],x['issue']); f=np.exp(lp(t)); b=P.pdf(t-l)/s0
    if not x['actual']:
        late=t>S.TODAY; f=np.where(late,np.exp(ls(S.TODAY)),f); b=np.where(late,P.sf(S.TODAY-l)[0]/s0,b)
    pre.append(np.log2((.95*f+.05*b)/b))
sim=np.array([sum(wt[x['cluster']]*pre[k][rng.integers(400)] for k,x in enumerate(RE)) for _ in range(10000)]); print('honest invented forecasters with the same errors: sum %.1f (95%% %.1f to %.1f); chance of a sum as low as seen: %.4f'%(np.median(sim),*np.percentile(sim,[2.5,97.5]),np.mean(sim<=obs)))
print('\n## all tier P forecasts: early or late (added later)')
last={}
for x in S.rows():
    if x['tier']!='P' or x['sort'] not in 'EWC': continue
    c=x['centre'] if x['centre'] else (x['lo']+x['hi'])/2; t=x['actual'] or S.TODAY; d=t-c; iv=c-x['last'] if x['last'] else np.nan; state='late' if d>0 else ('early' if x['actual'] else 'open'); last.setdefault(x['cluster'],[]).append(state)
    print('  %-13s %-26s %9.2f  %s%8.2f yr  %6.0f%% of the interval  %s'%(x['star'],x['who'],c,' ' if x['actual'] else '>',d,100*d/iv,state))
v={k:max(set(a),key=a.count) for k,a in last.items()}; print({q:sum(z==q for z in v.values()) for q in ('late','early','open')},v)
print('\n## what the next eruption of T CrB will decide: chance by luck under the mixture')
post={k:pw[k]*s[k]/tot for k in M}; P=lambda a,b:sum(post[k]*(M[k].sf(a-T0)[0]-M[k].sf(b-T0)[0])/s[k] for k in M)
for n,a,b in (('Schneider 8 Feb 2027 +-8 d',2027.082,2027.126),('Sello 2027.1545 +-0.09',2027.0645,2027.2445),('Binder and Graun late Feb to late May 2027',2027.15,2027.41),('Knight and Lindley 1946, until end of 2027',S.TODAY,2028.0),('Schaefer 2023a within 2 sigma, until 2028.1',S.TODAY,2028.1),('Pei 2026 within 2 sigma, until 2029.03',S.TODAY,2029.03),('Pei 2026 deficit case, May 2029 or later',2029.4,2300),('Kamaya and Endo Jan to Aug 2027 (Z)',2027.0,2027.67),('Liu Dec 2029 to Feb 2031 (Z)',2029.92,2031.12)): print('  %-45s %.4f'%(n,P(a,b)))
print('any Schneider date +-8 d, in any year: %.3f'%(16/227.5687))
