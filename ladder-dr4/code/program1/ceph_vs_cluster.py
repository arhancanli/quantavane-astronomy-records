"""Test 3: Cepheid parallax minus host-cluster parallax. usage: ceph_vs_cluster.py dr3|dr4"""
import sys,re,csv,json,numpy as np
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import cluster_zp as cz,h0
def run(rel,verbose=True):
    D=cz.D; idx={}
    for l in open(D+'hr_clusters.tsv'):
        v=l.split('\t')
        if len(v)>5: idx[re.sub(r'[^A-Za-z0-9]','',v[0]).lower()]=v[1].strip()
    S={}
    for m in csv.DictReader(open(D+'r22b_members.csv')): S.setdefault(m['cluster'],[]).append((m['dr3_id'],'f'))
    Pm=cz.cluster_means(S,cz.load(rel,'gaia/cm')); A=h0.raw(rel); R=[]
    for r in csv.DictReader(open(D+'ceph_r22b.csv')):
        c=idx.get(re.sub(r'[^A-Za-z0-9]','',r['cluster']).lower()); a=A.get(h0.ID[r['name']])
        if c in Pm and a: p=Pm[c]; R.append((r['name'],a[0][0]-p[0],np.sqrt(a[0][1]**2+p[1]**2+(5*(p[0]/1e3)**2)**2),a[0][2],a[0][5],p[0],p[1],p[2]))
    out={}
    for t,k in (('all',[True]*len(R)),('good astrometry',[bool(x[4]) for x in R])):
        d=np.array([x[1] for x,q in zip(R,k) if q]);s=np.array([x[2] for x,q in zip(R,k) if q]); w=1/s**2;m=(w*d).sum()/w.sum();chi=(w*(d-m)**2).sum();e=w.sum()**-.5*max(1,(chi/(len(d)-1))**.5); out[t]=(m,e)
        print(f'{rel} {t}: Cepheid minus cluster {m:+.1f} +- {e:.1f} uas  chi2 {chi:.1f} for {len(d)}; median {np.median(d):+.1f}')
    if verbose:
        for x in R: print('  %-9s G %4.1f diff %+7.1f +- %5.1f good %d  cluster %.0f +- %.1f (%d stars)'%(x[0],x[3],x[1],x[2],x[4],x[5],x[6],x[7]))
    return out
if __name__=='__main__': run(sys.argv[1])
