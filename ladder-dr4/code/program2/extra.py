import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import io,contextlib,pickle
import a2,b2
from c2 import *
b=io.StringIO()
with contextlib.redirect_stdout(b): L4=a2.build(4); L3=a2.build(3); d,C,zc,dep=a2.vec(L4,4)
C=C+zc; n=len(d); e=np.sqrt(np.diag(C)); q=b2.tfit(d,e,np.ones(n)); J=np.array([b2.tfit(np.delete(d,i),np.delete(e,i),np.ones(n-1))[0] for i in range(n)]); print(f'(a) Student-t estimate {1000*q[0]:+.1f} +- {1000*math.sqrt((n-1)/n*np.sum((J-J.mean())**2)):.1f}')
nmz=[nm(t['Cepheid']) for t,s,c in L4]; m,em,x,w=gls(d,C); print('leave one out, largest changes of the mean:',sorted([(round(1000*(gls(np.delete(d,i),np.delete(np.delete(C,i,0),i,1))[0]-m),1),nmz[i]) for i in range(n)],key=lambda z:-abs(z[0]))[:5])
for lab,k in (('gof < 5',np.array([F(s['gof'])<5 for t,s,c in L4])),('gof >= 5',np.array([F(s['gof'])>=5 for t,s,c in L4])),('without V340 Nor, DL Cas, WX Pup',np.array([z not in('V340 NOR','DL CAS','WX PUP') for z in nmz])),('G < 9',np.array([F(s['gmag'])<9 for t,s,c in L4])),('G >= 9',np.array([F(s['gmag'])>=9 for t,s,c in L4]))): k=np.where(k)[0]; a2.est(d[k],C[np.ix_(k,k)],lab,False)
c3={t['Cluster']:c for t,s,c in L3}; c4={t['Cluster']:c for t,s,c in L4}; z=np.array([1000*(c4[k]['m']-c3[k]['m']) for k in c4 if k in c3]); print(f'corrected parallax of the faint members, DR4 - DR3: mean {z.mean():+.1f} +- {z.std(ddof=1)/len(z)**.5:.1f} median {np.median(z):+.1f} scatter {z.std(ddof=1):.0f} uas in {len(z)} clusters')
# absolute check of the FAINT members: 2022 HST photometry of cluster Cepheids with the luminosity from LMC + NGC 4258
P={}
for l in open(D+'r22b_arxiv2208.01045.txt'):
    g=re.match(r'^([A-Z0-9]{1,5}-[A-Z]{3}) ([\d.]+ .*)(Gold|Silver)',l)
    if g: v=g[2].split(); P[nm(g[1])]=[F(x) for x in v[:10]]
h=H0(drop=H0()[4]+H0()[5]); M0,sM0=h[2],h[3]; R=[]
for t,s,c in L4:
    k=nm(t['Cepheid'])
    if k in P: v=P[k]; f=10**(-.2*(v[7]-M0+3.299*(v[0]-1)+.217*v[9]-10)); R.append((c['m']-f,f,math.hypot(v[8],.06),c['e'],k,s))
r,f,sm,ec=(np.array([x[i] for x in R]) for i in range(4)); V0=np.diag((.4605*f*sm)**2+ec**2+.0053**2+(.001*f*f*5)**2)
for lab,CC in (('luminosity fixed',V0),('with luminosity error',V0+np.outer(.4605*f,.4605*f)*sM0**2)): mm,ee,xx,_=gls(r,CC); print(f'faint cluster members minus photometric parallax (M {M0:.3f} +- {sM0:.3f} without Milky Way), {lab}: {1000*mm:+.1f} +- {1000*ee:.1f} uas, n {len(r)}, chi2 {xx:.1f}')
e1=np.array([1.1*F(x[5]['parallax_error']) for x in R]); r2=r+corr4([x[5] for x in R])-np.array([x[0]+x[1] for x in R]); CC=V0-np.diag(ec**2)+np.diag(e1**2)+np.outer(.4605*f,.4605*f)*sM0**2; mm,ee,xx,_=gls(r2,CC); print(f'the same Cepheids, their own parallaxes: {1000*mm:+.1f} +- {1000*ee:.1f}, chi2 {xx:.1f}')

# added with change 1: what each outside claim about the BRIGHT end predicts for my two star tests (bright minus faint), with 5 uas systematic
r=b2.run(4); print()
G8=np.array([F(s['gmag'])<8.5 for t,s,c in L4]); k=np.where(G8)[0]; a2.est(d[k],C[np.ix_(k,k)],'Cepheids with G < 8.5',False)
