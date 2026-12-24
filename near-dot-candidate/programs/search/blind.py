"""blind look: PASS+GREY, 20 random others, 30 controls, random numbers, no names. key goes to blind_key.json (not printed)."""
import sys,json,random,math; sys.path.insert(0,'cal'); import numpy as np
from spec import design
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
random.seed(20261224); wb=np.arange(400,652,2.); wr=np.arange(640,980,2.); Db=design('bp',wb); Dr=design('rp',wr)
M=json.load(open('main_measured.json')); S={}
for l in open('xp/main.jsonl'): d=json.loads(l); S[d['source_id']]=d
for l in open('xp/main_bp.jsonl'):
    d=json.loads(l); S[d['source_id']]['bp']=d.get('bp')
C={}
for f in ('ids_controls.txt','ids_c3.txt','ids_c4.txt'):
    for l in open(f): x=l.split(); C[x[0]]=x[1:]
Z={json.loads(l)['source_id']:json.loads(l) for l in open('xp/controls.jsonl')}
P=[s for s in M if M[s]['A'] in('PASS','GREY') and S[s].get('bp')]; O=random.sample(sorted(s for s in M if s not in P and S[s].get('bp')),min(20,sum(1 for s in M if s not in P and S[s].get('bp'))))
cc=[s for s in Z if Z[s].get('bp') and Z[s].get('rp')]; dots=[s for s in cc if C[s][0]=='dot']; far=[s for s in cc if C[s][0]=='farqso']; pea=[s for s in cc if C[s][0] in('pea',)]; oth=[s for s in cc if C[s][0] in ('sy1','emg')]
K=dots+random.sample(far,9)+random.sample(pea,8)+random.sample(oth,8); A=[(s,'main',S[s]) for s in P+O if s not in K]+[(s,'control',Z[s]) for s in K]; random.shuffle(A); key={}
per=30
for p in range(0,len(A),per):
    f,ax=plt.subplots(6,5,figsize=(21,17)); ax=ax.ravel()
    for i,(s,w,d) in enumerate(A[p:p+per]):
        n=p+i+1; key[n]=(s,w); a=ax[i]; r=np.dot(d['rp'],Dr); m=np.median(r[(wr>700)&(wr<940)]); a.plot(wr,r/m,'r',lw=1.1); y=r/m
        if d.get('bp'): b=np.dot(d['bp'],Db)/m; a.plot(wb,b,'b',lw=1.1); y=np.r_[y[wr<945],b[wb>430]]
        a.set_ylim(-.5,min(12,max(2.5,1.08*np.max(y)))); a.set_title('%d'%n,fontsize=12); a.grid(alpha=.35); a.set_xticks(range(400,1000,50)); a.tick_params(labelsize=7)
    plt.tight_layout(); plt.savefig('blind_%d.png'%(p//per+1),dpi=62); plt.close()
json.dump(key,open('blind_key.json','w')); print('RESULT pages',math.ceil(len(A)/per),'objects',len(A),'controls',len(K))
