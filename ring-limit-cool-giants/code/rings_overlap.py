# overlap of the Kepler part with Aizawa 2018 and of the TESS part with Umetani 2025
import re,pandas as pd
T=pd.read_csv('data/targets.csv'); T=T[T.kind=='cool']; H='data/'; toi=pd.read_csv(H+'toi.csv'); koi=pd.read_csv(H+'koi.csv')
u=open('map/umetani.one',errors='ignore').read(); a=open('map/aizawa18.one',errors='ignore').read()
def tn(r): j=toi.index[(toi.tid==r.tic)&(abs(toi.pl_orbper/r.pl_orbper-1)<.02)]; return '%.2f'%float(toi.toi[j[0]]) if len(j) else ''
def kn(r): j=koi.index[(abs(koi.koi_period/r.pl_orbper-1)<.001)&(abs(koi.ra-r.ra)<.01)&(abs(koi.dec-r.dec)<.01)]; return str(koi.kepoi_name[j[0]]) if len(j) else ''
t=T[T.src=='tess'].copy(); t['nr']=[tn(r) for r in t.itertuples()]; k=T[T.src=='kepler'].copy(); k['nr']=[kn(r) for r in k.itertuples()]
t['searched']=[x!='' and re.search(r'(?<![\d.])'+re.escape(x)+r'(?!\d)',u) is not None for x in t.nr]; k['searched']=[x!='' and re.search(r'(?<!\d)'+str(int(x[1:6]))+r'\.'+x[-2:]+r'(?!\d)',a) is not None for x in k.nr]
print('TESS cool',len(t),'with TOI number',(t.nr!='').sum(),'in Umetani',t.searched.sum(),'| Kepler cool',len(k),'with KOI',(k.nr!='').sum(),'in Aizawa 2018',k.searched.sum()); pd.concat([t,k])[['id','nr','searched']].to_csv('data/searched.csv',index=False)
