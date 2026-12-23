"""rank VarWISE main-sequence stars by a true W2 amplitude larger than the W1 one (warm dust), write data/vwsel.csv"""
import csv,numpy as np,collections
D='collisions/data/'; R=[]
for v in ('cv','sn','unclear','yso','agn','lpv','cep'): R+=list(csv.DictReader(open(D+f'vw_{v}.csv')))
f=lambda x:float(x) if x else np.nan; g=lambda c:np.array([f(r[c]) for r in R])
w1,w2,a1,a2,plx,G,J,K=map(g,('w1mag','w2mag','w1_amp','w2_amp','plx','gmag','jmag','kmag')); MW=w1+5*np.log10(plx/100); MG=G+5*np.log10(plx/100); JK=J-K; bp=g('bpmag')-g('rpmag')
def base(m,a):
    x=np.arange(6,16,.25); y=np.array([np.percentile(a[(m>q)&(m<=q+.5)],15) if ((m>q)&(m<=q+.5)).sum()>30 else np.nan for q in x]); k=np.isfinite(y); return np.interp(m,x[k]+.25,y[k])
n1,n2=base(w1,a1),base(w2,a2); t1=np.sqrt(np.clip(a1**2-n1**2,0,None)); t2=np.sqrt(np.clip(a2**2-n2**2,0,None))
d1=309.54*10**(-.4*w1)*(10**(.4*t1)-1); d2=171.787*10**(-.4*w2)*(10**(.4*t2)-1); r=d2/np.maximum(d1,1e-9)
ok=(MW>1.0)&(MW<8)&(w1-w2<0.35)&(JK<1.3)&(w1>7.5)&(g('known_extragalactic')!=1)
s=ok&(t2>0.15)&(t2>1.15*t1)&(r>0.7)&(a2>1.6*n2)
print(ok.sum(),'selected',s.sum(),collections.Counter(np.array([x['vartype'] for x in R])[s])); 
for q in ('J180514.74-591837.4','J064804','J124519','J08152','J07472','J23095'):
    for i,x in enumerate(R):
        if q in x['designation']: print(q,x['vartype'],w1[i],w2[i],a1[i],a2[i],'noise',n1[i].round(3),n2[i].round(3),'true',t1[i].round(3),t2[i].round(3),r[i].round(2),MW[i].round(2),s[i])
S=np.where(s)[0]; score=(t2-t1)[S]/n2[S]; S=S[np.argsort(-score)]
w=csv.writer(open(D+'vwsel.csv','w')); w.writerow(['id','ra','dec','G','vartype','w1','w2','t1','t2','ratio','MW','MG','bprp','JK','w3','plx','simbad','blend','latent'])
for i in S: w.writerow([R[i]['designation'].replace('VarWISE ',''),R[i]['ra'],R[i]['dec'],G[i],R[i]['vartype'],w1[i],w2[i],round(t1[i],3),round(t2[i],3),round(r[i],2),round(MW[i],2),round(MG[i],2),round(bp[i],2),round(JK[i],2),R[i]['w3mag'],plx[i],R[i]['simbad_type'],R[i]['blended_source'],R[i]['latent_artifact']])
print(len(S)); print(np.histogram(w2[S],[7,9,11,12,13,14,15,16]))
