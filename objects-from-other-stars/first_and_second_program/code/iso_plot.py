import numpy as np,sys,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
src=open('code/iso_answer.py').read().split("print('== Rubin')")[0].replace('print(','(lambda *a,**k:None)('); exec(src)
f,(a,b)=plt.subplots(1,2,figsize=(11,4.3)); T=o['pre']+o['post']
rows=[('Do et al. 2018 (printed)',.2,None),('size 1I only: 1I, until Oct 2017',1/o['pre'],[z/o['pre'] for z in gar(1,.683)]),('size 1I only: until Dec 2026',1/T,[z/T for z in gar(1,.683)])]
for q in (4.,3.5,3.,2.5): E=(fold(Hg,post,q)+fold(Hg,pre,q))/.1; rows.append(('size law q=%.1f: until Dec 2026'%q,1/E,[z/E for z in gar(1,.683)]))
for i,(l,v,r) in enumerate(rows[::-1]):
    a.plot(v,i,'ks' if r is None else 'o',color='k' if r is None else 'C0')
    if r: a.plot(r,[i,i],'C0-')
a.axvspan(.1,.24,color='0.88'); a.set_yticks(range(len(rows))); a.set_yticklabels([x[0] for x in rows[::-1]],fontsize=8); a.set_xscale('log'); a.set_xlabel('inert objects with H < 22 per cubic au (68 percent ranges; grey: values used in forecasts)',fontsize=8)
qs=(2.5,2.8,3.,3.5,4.); b.bar(np.arange(5)-.2,[fold(Hg,post,q) for q in qs],.4,label='expected since Oct 2017 at 0.1 per cubic au'); b.bar(np.arange(5)+.2,[fold(Hg,post,q)/2 for q in qs],.4,label='same, half the survey reach'); b.axhline(0.02,color='r',lw=2,label='found, inert: 0'); b.axhline(2,color='g',ls='--',label='found, active: 2 (2I, 3I)'); b.set_xticks(range(5)); b.set_xticklabels(['q=%.1f'%q for q in qs]); b.legend(fontsize=7); b.set_ylabel('objects from other stars'); plt.tight_layout(); plt.savefig('plots/result.png',dpi=130)
