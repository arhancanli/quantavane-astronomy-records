"""Program 2, written apart from dl_fit.py: frame from the pole by spherical trigonometry, motions rotated by moving each star for 1000 years, stream reference = local weighted mean of stream stars at the same phi1,
no mixture: clipped weighted means with the background taken out by equal-area boxes, errors from the bootstrap. Nothing imported from our other files."""
import csv,json,math,random,os
import numpy as np
B=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/data/'; rnd=np.random.default_rng(2)
z=np.array([0.7147776536,0.4930681392,0.4959603976]); PRA,PDE=math.atan2(z[1],z[0]),math.asin(z[2])      # pole of GD-1 (Koposov+2010)
def fr(ra,de):
    a=np.radians(ra)-PRA; de=np.radians(de); s=np.sin(de)*np.sin(PDE)+np.cos(de)*np.cos(PDE)*np.cos(a); la=np.arctan2(np.cos(de)*np.sin(a),np.sin(de)*np.cos(PDE)-np.cos(de)*np.sin(PDE)*np.cos(a)); return -np.degrees(la),np.degrees(np.arcsin(s))
x0=np.array([-0.4776303088,-0.1738432154,0.8611897727]); L0=fr(np.degrees(math.atan2(x0[1],x0[0])),np.degrees(math.asin(x0[2])))[0]
y0=np.array([0.510844589,-0.8524449229,0.111245042]); sg=np.sign(((fr(np.degrees(math.atan2(y0[1],y0[0])),np.degrees(math.asin(y0[2])))[0]-L0+180)%360)-180)
def frame(ra,de): l,b=fr(ra,de); return sg*((l-L0+180)%360-180),b
rows={}
for r in csv.DictReader(open(B+'dr4_strip.csv')):
    i=r['dr3_source_id']
    if r['pmra'] and (i not in rows or float(r['angular_distance'])<float(rows[i]['angular_distance'])): rows[i]=r
v=lambda c: np.array([float(r[c]) if r[c] not in('','null') else np.nan for r in rows.values()])
ra,de,ma,md,sa,sd,G,ru,px,ep=map(v,['ra','dec','pmra','pmdec','pmra_error','pmdec_error','phot_g_mean_mag','ruwe','parallax','parallax_error'])
p1,p2=frame(ra,de); T=1e3; q1,q2=frame(ra+ma*T/3.6e6/np.cos(np.radians(de)),de+md*T/3.6e6); m1=(q1-p1)*3.6e6/T*np.cos(np.radians(p2)); m2=(q2-p2)*3.6e6/T; s=np.sqrt((sa**2+sd**2)/2)
ok=(ru<1.4)&(s<.25)&(np.abs(px-.125)<3*ep+.05); p1,p2,m1,m2,s,G=[x[ok] for x in(p1,p2,m1,m2,s,G)]; print('stars',ok.sum())
# stream line on the sky: running median of stars whose motion is within 0.3 of the local mode
def mode(x,w=.12): x=np.sort(x); n=np.searchsorted(x,x+w)-np.arange(len(x)); j=n.argmax(); return x[j]+w/2
cen=np.arange(-60,-14,2.); LY=[];L1=[];L2=[]
for c in cen:
    k=(np.abs(p1-c)<2)&(np.abs(p2+.0)<2.5); a,b=mode(m1[k],.2),mode(m2[k],.2)
    for _ in range(6):
        g=(np.abs(p1-c)<2)&(np.abs(m1-a)<3*np.hypot(s,.08))&(np.abs(m2-b)<3*np.hypot(s,.06)); y=np.median(p2[g]) if _==0 else y; h=g&(np.abs(p2-y)<.5); y=np.median(p2[h]); w=1/(s[h]**2+.08**2); a,b=(m1[h]*w).sum()/w.sum(),(m2[h]*w).sum()/w.sum()
    LY.append(y);L1.append(a);L2.append(b)
LY,L1,L2=map(np.array,(LY,L1,L2)); sm=lambda y: np.polyval(np.polyfit(cen+37,y,4),cen+37); d=p2-np.interp(p1,cen,sm(LY)); D1=m1-np.interp(p1,cen,sm(L1)); D2=m2-np.interp(p1,cen,sm(L2))
yy=lambda x: np.interp(x,[-37,-35.,-33.,-31.,-29.,-27.],[.4,.5,.75,1.05,1.25,1.4])
def mean(k,D,sc):
    x,w=D[k],1/(s[k]**2+sc**2); m=(x*w).sum()/w.sum()
    for _ in range(8): g=np.abs(x-m)<3*np.sqrt(1/w); m=(x[g]*w[g]).sum()/w[g].sum()
    return m,g.sum()
def spur(lo=-36,hi=-27,hw=.35,ext=None,lab='spur box',w1=.7,w2=.45,quiet=False):
    k=(p1>lo)&(p1<hi)&(np.abs(d-yy(p1))<hw)&(np.abs(D1)<w1)&(np.abs(D2)<w2)
    if ext is not None: k&=ext
    j=np.where(k)[0]; a,b=mean(j,D1,.1)[0],mean(j,D2,.05)[0]; bo=np.array([[mean(t,D1,.1)[0],mean(t,D2,.05)[0]] for t in(rnd.choice(j,len(j)) for _ in range(400))]); ea,eb=bo.std(0)
    if not quiet: print('%-28s n=%2d d_mu1 %+.3f +- %.3f  d_mu2 %+.3f +- %.3f'%(lab,len(j),a,ea,b,eb))
    return j,a,ea,b,eb
j,a,ea,b,eb=spur()
nb=[((p1>-36)&(p1<-27)&(np.abs(d-yy(p1)-sh)<.35)&(np.abs(D1)<.7)&(np.abs(D2)<.45)).sum() for sh in(-3.2,-2.5,2.6)]; print('background stars expected in the box',np.mean(nb).round(1),nb)
spur(hi=-30,lab='only phi1<-30'); spur(hw=.25,lab='half width 0.25'); spur(hw=.5,lab='half width 0.5'); spur(ext=G<19,lab='G<19'); spur(ext=G>=19,lab='G>=19'); spur(w1=1.2,w2=.6,lab='wide motion window'); spur(ext=G>14,lab='without the giant G=13.3')
# printed curves read by eye-independent interpolation of the drawing's points
P=json.load(open(B+'bonaca2019_fig4_points.json'))
for n,cx,x0 in(('A',67,66.7),('B',219,218.62796),('C',371,370.55592)):
    q=np.array(P[f'{cx}_194']); X=(q[:,0]-x0-24.22368)/4.844736-50; Y=(q[:,1]-263.017079)/98.8074; k=(X>-38.5)&(Y>.03)&(X<-25); X,Y=X[k],Y[k]; e=[Y[(np.abs(X-c)<.8)].min() if (np.abs(X-c)<.8).any() else np.nan for c in(-36,-35,-34,-33,-32,-31,-30,-29)]  # lowest branch of the drawing: the mildest reading
    e=np.array(e); g=np.isfinite(e); t=np.interp(p1[j],np.array([-36,-35,-34,-33,-32,-31,-30,-29.])[g],e[g]); w=1/(s[j]**2+.1**2); keep=np.abs(D1[j])<.45+t; A=(w*t*D1[j])[keep].sum()/(w*t*t)[keep].sum(); bo=[]
    for _ in range(500): u=rnd.choice(np.where(keep)[0],keep.sum()); bo.append((w*t*D1[j])[u].sum()/(w*t*t)[u].sum())
    print('printed',n,'mildest reading, mean',t.mean().round(2),': amplitude %.2f +- %.2f'%(A,np.std(bo)),' printed is off by %.1f sigma'%((1-A)/np.std(bo)))
# controls: 40 boxes of 27 stars on the stream elsewhere
c=[]; pool=np.where((np.abs(d)<.35)&(np.abs(D1)<.7)&(np.abs(D2)<.45)&((p1<-48)|(p1>-26)))[0]
for _ in range(300): t=rnd.choice(pool,27,replace=False); c.append([mean(t,D1,.1)[0],mean(t,D2,.05)[0]])
print('27 stream stars elsewhere, 300 draws: mean',np.mean(c,0).round(3),'scatter',np.std(c,0).round(3))
# radial velocities, DESI DR2 member table of Jarvis+2026
from astropy.table import Table
t=Table.read(B+'jarvis/x/Table7_all.fits'); q1,q2,V,E=[np.array(t[x],float) for x in('phi1','phi2','VGSR','V_ERR')]; pt=np.array(t['P_THIN']+t['P_COCOON'],float); dd=q2-np.interp(q1,cen,sm(LY)); k=(np.abs(dd)<.4)&(pt>.5)&(q1>-60)&(q1<-15)&(E<8); co=np.polyfit(q1[k]+37,V[k],3,w=1/np.hypot(E[k],3))
for _ in range(4): r=V-np.polyval(co,q1+37); kk=k&(np.abs(r)<3*np.hypot(E,3)); co=np.polyfit(q1[kk]+37,V[kk],3,w=1/np.hypot(E[kk],3))
r=V-np.polyval(co,q1+37); u=(q1>-36)&(q1<-27)&(np.abs(dd-yy(q1))<.35)&(pt>.5)&(E<8); w=1/(E[u]**2+3**2); print('DESI spur stars',u.sum(),'dVr %.2f +- %.2f km/s (own scatter 3 assumed)'%((r[u]*w).sum()/w.sum(),w.sum()**-.5),'values',np.sort(r[u]).round(1)); print('RESULT second program done')
