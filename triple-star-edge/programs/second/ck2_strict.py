import sys; sys.path.insert(0,sys.argv[1]); from ck2_lib import *
T=sample(); V={r['source_id']:r for r in csv.DictReader(open(D+'val.csv'))}; x=np.log10(T['R']/MA01(T['eo'],T['ei'],T['q'])); T['x']=x
g=lambda c: np.array([f(V.get(i,{}).get(c)) for i in T['id']]); k0=g('dbic_k0'); k1=g('dbic_k1'); d1=g('dfreq_h3'); d2=g('dfreq2_h3'); c2=g('reduced_chi2_without_jitter')
df=1/T['Pi']-1/T['Po']; why=lambda j: ''.join(c for c,b in zip('Fpzbn',(df[j]<=.0015,T['eplx'][j]>=.04,not(k0[j]>20 and k1[j]>20),False,False)) if b) or ('ok' if T['strict'][j] else '?')
k=pick(T)&(x<-.03); print('5-sigma stars with x<-0.03: strict',(k&T['strict']).sum(),'not strict',(k&~T['strict']).sum()); from collections import Counter; print('reason of rejection (F frequency rule, p parallax error, z BIC, ? visits or covariance):',Counter(why(j) for j in np.where(k&~T['strict'])[0]))
for lab,m in(('all 5 sigma, x>0.05',pick(T)&(x>.05)),('x<-0.03',k)): print(lab,'rejected by strict: %.2f'%np.mean(~T['strict'][m]),'by the frequency rule: %.2f'%np.mean(df[m]<=.0015))
print('not strict, x<-0.03, not by the frequency rule:'); 
for j in np.argsort(x):
    if k[j] and not T['strict'][j] and df[j]>.0015: print(T['id'][j],'P %.1f %.1f eo %.3f+-%.3f ei %.2f+-%.2f x %.3f sig %.0f %.0f J %.0f %.0f G %.1f ruwe %.1f eplx %.3f dbic1 %.0f h3 %.1e why %s'%(T['Pi'][j],T['Po'][j],T['eo'][j],T['eeo'][j],T['ei'][j],T['eei'][j],x[j],T['ai'][j]/T['eai'][j],T['ao'][j]/T['eao'][j],T['J1'][j],T['J2'][j],T['G'][j],T['ruwe'][j],T['eplx'][j],k1[j],min(d1[j],d2[j]),why(j)))
s=pick(T,a_sig=8,strict=1); Rw=MA01(T['eo'],T['ei'],T['q']); fr=1+.0015*T['Po']; print('strict 8 sigma n',s.sum(),': stars whose own wall lies within the frequency rule (rule > 0.8 wall):',(s&(fr>.8*Rw)).sum(),'| Po>1500:',(s&(T['Po']>1500)).sum())
rng=np.random.default_rng(3); J=np.where(s)[0]; o=np.repeat(J,50); i=rng.choice(J,len(o)); R=T['Po'][o]/T['Pi'][i]; xx=np.log10(R/MA01(T['eo'][o],T['ei'][i],T['q'][o])); ok=R>1.25; ru=1/T['Pi'][i]-1/T['Po'][o]>.0015
print('random pairs per 1 sample below 0.89 wall: all %.1f, passing the frequency rule %.1f ; seen %d'%((ok&(xx<np.log10(.89))).sum()/50,(ok&ru&(xx<np.log10(.89))).sum()/50,(s&(x<np.log10(.89))).sum()))
# permutation of e_out among stars with like P_out AND like ratio: tests an edge in ratio alone
s2=s&(T['Po']<1500)
for lab,m in(('all',s),('P_out<1500 (frequency rule harmless)',s2)):
    J=np.where(m)[0]; lr=np.log10(T['R'][J]); obs=(x[J]<-.05).sum(); C=[]; Q=[]
    for _ in range(2000):
        p=np.argsort(lr+rng.normal(0,.10,len(J))); e=T['eo'][J][p]; b=(np.arange(len(J))//8); e2=e.copy()
        for h in np.unique(b): w=np.where(b==h)[0]; e2[w]=e[rng.permutation(w)]
        y=lr[p]-np.log10(MA01(e2,T['ei'][J][p],T['q'][J][p])); C.append((y<-.05).sum())
    print('e_out swapped among 8 stars of like ratio,',lab,'n',len(J),': below -0.05 dex seen',obs,'expected %.1f (min of 2000: %d)'%(np.mean(C),min(C)))
