"""own check of pulsations at whole multiples of the orbit: residuals after tide+heat+beaming, pulse masked, amplitude at n/P against the local level between the multiples; five shifted combs as control"""
import sys,json,csv,numpy as np,collections,time; H='./'; O=H+'check/'; sys.path.insert(0,O+'code'); import refgp as G; from judge import judge
R={r['id']:r for r in map(json.loads,open(O+'out/runall.jsonl')) if r['k']=='T'}; rc={r['id']:r for r in csv.DictReader(open(O+'out/recount.csv'))}; D={(o:=json.loads(l))['id']:o for l in open(H+'search/out/stars.jsonl')}; out=[]; t0=time.time()
for i in [i for i,r in rc.items() if r['cls_ref'] in('A','pending')]:
    r=R[i]; k=judge(r)[1]; p=r[k]; P,T=p['P'],p['T']; S=G.read(f'{H}search/second/lc/{i}.npz',k,3.,8); s=G.Star.__new__(G.Star); s.e=r['e']; s.w=np.radians(r['w']); s.ph,s.nu,s.r=G.orb(r['e']); s.nu=np.unwrap(s.nu); t=np.concatenate([a[0] for a in S]); y=np.concatenate([a[1] for a in S]); seg=np.concatenate([np.full(len(a[0]),n) for n,a in enumerate(S)])
    x=((t-T)/P+.5)%1-.5; C=s.cols(x); B=[C['beam'],C['a'],C['b'],C['h'],C['hs']]
    for n in np.unique(seg):
        g=seg==n; u=(t-t[g].mean())/(np.ptp(t[g])/2)
        for q in range(4 if np.ptp(t[g])>8 else 3): B.append(np.where(g,u**q,0))
    B=np.array(B).T; w=np.ones(len(t),bool)
    for _ in range(4): c=np.linalg.lstsq(B[w],y[w],rcond=None)[0]; e=y-B@c; w=np.abs(e)<4.5*1.4826*np.median(np.abs(e[w]))
    m=w&(np.abs(x)>min(.12,.7*p['fw']))
    for a,d,h in D[i]['ecl']: m&=np.abs((x-a+.5)%1-.5)>h/2+.02
    if m.sum()<400: continue
    t2,e2=t[m]-T,e[m]-e[m].mean(); nm=int(min(9*P,110)); fr=np.arange(3,nm+1,.05); A=np.abs(np.exp(-2j*np.pi*np.outer(fr/P,t2))@e2)*2/len(t2)
    def comb(dl):
        b=(0,)
        for n in range(4,nm):
            a=A[int(round((n+dl-3)/.05))]; lo=(np.abs(fr-n-dl)<2.5)&(np.abs((fr-dl+.5)%1-.5)>.2); base=np.median(A[lo]); z=a/base; nb=max(A[int(round((n+dl-3-1)/.05))],A[int(round((n+dl-3+1)/.05))] if n+1<nm else 0)
            if z>4.5 and a>1.8*nb and z>b[0]:
                pk=A[(np.abs(fr-n-dl)<.45)].max(); 
                if a<.85*pk: continue
                b=(round(float(z),1),n,round(float(a*1e6)))
        return b
    h=comb(0.); f=[comb(d) for d in(.2,.35,.5,.65,.8)]; out.append(dict(id=i,tic=rc[i]['tic'],P=P,h=h,false=[q for q in f if q[0]],first=[q[1] for q in (D[i].get('harm') or [])[:3]]))
json.dump(out,open(O+'out/teo.json','w')); H1=[o for o in out if o['h'][0]]; print('stars',len(out),'with a multiple',len(H1),'false combs',sum(len(o['false']) for o in out),'of',5*len(out),'first has',sum(bool(o['first']) for o in out),'both',sum(bool(o['first']) and bool(o['h'][0]) for o in out),'same number',sum(o['h'][0] and o['h'][1] in o['first'] for o in out),round(time.time()-t0),'s')
for o in sorted(H1,key=lambda o:-o['h'][0]): print(o['tic'],round(o['P'],3),o['h'],'first',o['first'])
