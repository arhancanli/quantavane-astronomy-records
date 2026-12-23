"""The rule that chose the 230 tested stars (run once by hand on 23 Dec 2026 11:34, copied from the log on 23 Dec 17:0x). Reads data/ranked.csv, compares with data/l_new.csv.
Cuts: not in a published heartbeat list; expected tide S > 400 ppm; star fills < 0.45 of the distance at closest approach; error of the predicted phase < 0.05; significance > 12; K > 8 km/s.
Order: S^0.7 x 10^(-0.12 G); the first 230."""
import csv, numpy as np
f=float; n=[r for r in csv.DictReader(open('data/ranked.csv')) if not r['known']]
nn=[r for r in n if f(r['S_ppm'])>400 and f(r['fill_peri'])<.45 and f(r['dphi'])<.05 and f(r['sig'])>12 and f(r['K'])>8]
s=np.log10([f(r['S_ppm']) for r in nn]); g=np.array([f(r['G']) for r in nn]); w=10**(.7*(s-3))*10**(-.12*(g-10)); pick=np.argsort(-w)[:230]
T=[r['source_id'] for r in csv.DictReader(open('data/l_new.csv'))]; mine=[nn[i]['source_id'] for i in pick]
print('unlisted good orbits',len(n),'after the cuts',len(nn),'| same 230:',set(mine)==set(T),len(set(mine)&set(T)),'same order',mine==T); S=[f(nn[i]['S_ppm']) for i in pick]; print('S range %.0f to %.0f, median %.0f; G %.2f to %.2f'%(min(S),max(S),np.median(S),g[pick].min(),g[pick].max())); print('double-lined (SB2) among 230:',sum('SB2' in nn[i]['type'] for i in pick)); import collections; print(collections.Counter(nn[i]['type'] for i in pick))
