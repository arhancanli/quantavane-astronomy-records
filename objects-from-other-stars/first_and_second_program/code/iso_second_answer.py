"""Program 2: the size-law test from its own exposures only (logs/second_*.txt), sizes H 16 to 24, against program 1 cut at the same sizes."""
import re,numpy as np,json,glob
E={}
for l in open('logs/second_old.txt').read().split('\n')+open('logs/second_rubin.txt').read().split('\n'):
    m=re.search(r'old surveys H ([\d.]+) active (\d): before 1I ([\d.e+]+), after ([\d.e+]+) au',l)
    if m: E[int(m[2]),float(m[1])]=(float(m[3]),float(m[4]))
P1={(d['act'],d['H']):(d['pre'],d['post']) for d in (json.load(open(f)) for f in glob.glob('results/oldcal_G_*.json'))}
for k in sorted(E): print('H %.1f active %d: program 2 %.4g / %.4g, program 1 %.4g / %.4g, ratio %.2f %.2f'%(k[1],k[0],*E[k],*P1[k],E[k][0]/P1[k][0],E[k][1]/P1[k][1]))
def tot(X,q,col):
    H=sorted(h for a,h in X if a==0 and 16<=h<=22.1); y=[np.log10(X[0,h][col]) for h in H]; z=np.arange(16,24,.01)+.005; s=(y[-1]-y[-2])/(H[-1]-H[-2]); L=np.where(z>H[-1],y[-1]+s*(z-H[-1]),np.interp(z,H,y)); al=(q-1)/5; return np.sum(.1*al*np.log(10)*10**(al*(z-22.25))*10**L)*.01
K=[k for k in E if k in P1]; Q={k:P1[k] for k in K}
for q in (2.5,2.8,3.,3.5,4.): print('q %.1f, H 16-24, expected since Oct 2017 at 0.1: program 2 %.2f, program 1 %.2f; before 1I %.2f, %.2f'%(q,tot(E,q,1),tot(Q,q,1),tot(E,q,0),tot(Q,q,0)))
