import csv,numpy as np; D='collisions/data/'; R=list(csv.DictReader(open(D+'vwsel.csv'))); f=float
ra=np.radians([f(r['ra']) for r in R]); de=np.radians([f(r['dec']) for r in R]); u=np.c_[np.cos(de)*np.cos(ra),np.cos(de)*np.sin(ra),np.sin(de)]; c=u@u.T; nn=(c>np.cos(np.radians(.35))).sum(1)-1
print('siblings within 0.35 deg:',np.bincount(np.minimum(nn,6))); BAD=('YSO','TTau','Orion','AGN','QSO','Galaxy','Mira','LongPeriod','Symb','C*','Be*','Cata','Nova','X','RRLyr','EclBin')
k=[i for i in range(len(R)) if nn[i]<=1 and not any(b in R[i]['simbad'] for b in BAD) and f(R[i]['w2'])<14.5 and f(R[i]['MW'])>1.2]; w2=np.array([f(R[i]['w2']) for i in k]); t2=np.array([f(R[i]['t2']) for i in k]); print(len(k))
k=[k[j] for j in np.argsort(-(t2/ (0.02+10**(.3*(w2-14))*.3)))][:1500]; w=csv.DictWriter(open(D+'vwlist.csv','w'),fieldnames=list(R[0])); w.writeheader(); w.writerows(R[i] for i in k); print(len(k),[ (R[i]['id'],R[i]['w2'],R[i]['t2'],R[i]['simbad']) for i in k[:6]])
