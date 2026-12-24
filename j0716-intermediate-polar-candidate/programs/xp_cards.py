"""Cards for reading the spectra without names: 36 spectra in random order, brightness taken out. Writes results/xp_cards_1.png, _2.png and the key results/xp_cards_key.csv (not to be opened before the marks are written).
usage: python xp_cards.py"""
import os,csv,random,numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as pl
from xp_index import W,STAR
H=os.path.dirname(os.path.abspath(__file__)); P=lambda *a: os.path.join(H,'..',*a); R=list(csv.DictReader(open(P('data','xp_stars.csv')))); F={r['source_id']:np.array([float(r['f%d'%x]) for x in W]) for r in csv.DictReader(open(P('data','xp_spectra.csv')))}

if os.path.exists(P('results','xp_cards_key.csv')): raise SystemExit('the cards of the paper are in results/; delete results/xp_cards_key.csv to draw new ones')
rng=random.SystemRandom(); pick=[(STAR,'star')]
for c,n in (('IP',5),('polar',5),('DN',5),('CV',2),('unfitted DQ',3),('DQ',6),('DA',4),('DC',3),('DB',2)): pick+=[(r['source_id'],c) for r in rng.sample([r for r in R if r['class']==c],n)]
rng.shuffle(pick)
for page in (0,1):
    fg,ax=pl.subplots(6,3,figsize=(15,17)); k=(W>=400)&(W<=850)
    for a,(j,(i,c)) in zip(ax.ravel(),list(enumerate(pick))[18*page:18*page+18]):
        f=F[i]; f=f/np.median(f[(W>560)&(W<700)]); a.plot(W[k],f[k],'k-',lw=1.1); a.set_ylim(max(0,f[k].min()*.9),min(f[k].max()*1.05,4)); a.set_xlim(400,850); a.text(.96,.86,'card %d'%(j+1),transform=a.transAxes,ha='right',fontsize=12)
        for x,s in ((434,'g'),(486.1,'b'),(656.3,'a')): a.axvline(x,color='r',lw=.5,ls=':')
        for x in (473.7,516.5,563.6): a.axvline(x,color='b',lw=.5,ls='--')
    fg.tight_layout(); fg.savefig(P('results','xp_cards_%d.png'%(page+1)),dpi=62); pl.close(fg)
w=csv.writer(open(P('results','xp_cards_key.csv'),'w')); w.writerow(['card','source_id','class']); [w.writerow([j+1,i,c]) for j,(i,c) in enumerate(pick)]; print('RESULT xp_cards',len(pick))
