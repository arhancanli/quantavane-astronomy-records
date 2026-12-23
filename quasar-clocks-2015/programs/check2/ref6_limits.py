import sys,json,numpy as np; sys.path.insert(0,'check2'); import ref2_core as r
from scipy.stats import norm,poisson
R=json.load(open('check2/out/sim.json')); res=json.load(open('check2/out/blind_res.json')); key=json.load(open('check2/out/KEY_sealed.json')); G=[x for x in res if x['tid'][0]=='G']; tr=np.array([x['V'][key[x['tid']]] for x in G]); nn=[x['n'] for x in G]; LB=dict(zip(nn,tr[:,0]))
S=r.combine(tr[:,1],tr[:,2]); sd=.056
def lim(S,sd,rr,srr=0.): x=np.linspace(0,3,6001); w=np.zeros_like(x); 
def lim(S,sd,rr): x=np.linspace(0,1.,4001); w=norm.pdf(S,x*rr,sd); c=np.cumsum(w); return x[np.searchsorted(c/c[-1],.95)]
print('slope %.3f +- %.3f'%(S,sd)); fg=np.mean([v[0]>np.log(10) for x in G for i,v in enumerate(x['V']) if i!=key[x['tid']]])
def cntlim(p1,p0,k=5,n=111):
    x=np.linspace(0,1,1001); w=poisson.pmf(k,n*(x*p1+(1-x)*p0)); c=np.cumsum(w); return x[np.searchsorted(c/c[-1],.95)]
for sc in('steady','low','red','am','saw','half','halflow','drift','coh3','halfcoh','drw','steep'):
    v=[q for k,q in R.items() if k.rsplit('_',1)[0]==sc]; m=lambda k:np.mean([q[k] for q in v]); rr=m('slope'); g=m('g10')
    print('%-6s rounds %d response %.2f +- %.2f | >10:1 %.0f of 111 | mix %.2f/%.2f | <-3 %.0f'%(sc,len(v),rr,np.std([q['slope'] for q in v]),g,np.mean([q['mix'][0] for q in v]),np.mean([q['mix'][1] for q in v]),m('l3')),'| phase error (cycles) mid/2017/2022/2025',np.round(np.mean([q['pe'] for q in v],0),2),'mean cos',np.round(np.mean([q['mc'] for q in v],0),2),'beyond 1/4 cycle',np.round(np.mean([q['q25'] for q in v],0),2),('| 95%% limit slope: seen %.2f, expected without luck (S=0) %.2f ; count: %.2f'%(lim(S,sd,rr),lim(0,sd,rr),cntlim(g/111,fg)) if sc not in('drw','steep') else ''))
# draws of the first program: its own estimate of the phase error
D=np.load('data/draws.npz'); E=json.load(open('data/open_rows.json')); import csv; ep={int(e['n']):e for e in csv.DictReader(open('data/ephem.csv'))}; mc=[];se=[]
for tt in(57800.,59900.,60900.):
    c=[];s=[]
    for n in range(1,112):
        d=D[str(n)]; e=ep[n]; x=2*np.pi*(tt-float(e['tmax_d'])); dp=(x*d[:,0]-np.arctan2(d[:,2],d[:,1])-x/float(e['P_drawn'])); dp=(dp/(2*np.pi)+.5)%1-.5; c.append(np.cos(2*np.pi*dp).mean()); s.append(1.4826*np.median(abs(dp-np.median(dp))))
    mc.append(np.mean(c)); se.append(np.median(s))
k=np.array([q[4] for q in E]); print('draws of the first program: phase error 2017/2022/2025',np.round(se,3),'mean cos',np.round(mc,2),'| kappa in its rows: mean %.2f, rows %d, >0.1: %d'%(k.mean(),len(k),(k>.1).sum()))
# raw F of the first program with own arithmetic, no kappa in the weights
q=[(x[1][0]/x[3],x[2][0][0]/x[3]**2,x[4]) for x in E]; a=np.array(q); W=1/(a[:,1]+.04); print('rows of the first program: plain weighted mean of a/A without kappa: %.3f +- %.3f (expected for true clocks about the mean kappa %.2f)'%((W*a[:,0]).sum()/W.sum(),W.sum()**-.5,(W*a[:,2]).sum()/W.sum()))
# loudest
rows=[l.split('\t') for l in open('data/graham15.tsv') if l[:8].strip().isdigit()]; num=lambda s: float(s) if s.strip() else np.nan
n=np.array([int(f[0]) for f in rows]); z=np.array([float(f[4]) for f in rows]); Pd=np.array([float(f[6]) for f in rows]); M=np.array([num(f[7]) for f in rows]); M=np.where(np.isfinite(M),M,np.nanmedian(M)); Dc=np.array([np.trapezoid(1/np.sqrt(.3*(1+np.linspace(0,x,300))**3+.7),np.linspace(0,x,300)) for x in z]); h2=10**(10/3*(M-9))*((1+z)/Pd)**(4/3)/Dc**2; h2/=h2.sum(); B=json.load(open('data/mix_open.json'))['lnB']
print('loudest: (n, share of the summed power, ln factor first program, ln factor check program):',[(int(n[i]),round(h2[i],2),round(B.get(str(n[i]),9),1),round(LB.get(int(n[i]),9),1)) for i in np.argsort(-h2)[:12]])
for th in(-3,): print('power carried by objects NOT excluded: by the first program %.2f, by the check program %.2f, by either not excluded %.2f'%(sum(h2[i] for i in range(111) if B.get(str(n[i]),0)>th),sum(h2[i] for i in range(111) if LB.get(int(n[i]),0)>th),sum(h2[i] for i in range(111) if B.get(str(n[i]),0)>th and LB.get(int(n[i]),0)>th)))
rng=np.random.default_rng(1); sh=np.array([h2[rng.permutation(111)[:rng.binomial(111,.12)]].sum() for _ in range(4000)]); print('if 12 percent of the objects at random are real, share of the power: median %.3f, 84 %.2f, 95 %.2f'%(np.median(sh),*np.percentile(sh,[84,95])))
# robustness: drop odd matches
bad={3,8,11,19,43,46,47,56,60,62,79,97,101,104,109,111}; q=[i for i,x in enumerate(nn) if x not in bad]; print('without the 16 with |G-V|>0.6: slope %.3f (n=%d)'%(r.combine(tr[q,1],tr[q,2]),len(q)))
