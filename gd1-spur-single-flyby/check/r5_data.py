"""Referee's measurement. No cut on motion decides who is a spur star: all colour-selected stars in the box are kept, the background comes from strips off the stream."""
import csv,sys; from r_common import *; from scipy.optimize import minimize
def rows(f):
    Q={}
    for r in csv.DictReader(open(f)):
        k=r['dr3_source_id']; 
        if k not in Q or float(r['angular_distance'])<float(Q[k]['angular_distance']): Q[k]=r
    return Q
def load(which='dr4'):
    Q=rows(L+'/data/dr4_strip.csv'); Q.update(rows(C+'/dr4_box.csv')); F=lambda c: np.array([float(r[c]) if r[c] not in('','null') else np.nan for r in Q.values()]); ids=np.array(list(Q))
    ra,de=F('ra'),F('dec'); p1,p2,m1,m2=frame(ra,de,F('pmra'),F('pmdec')); v1,v2,c=cov(ra,de,F('pmra_error'),F('pmdec_error'),F('pmra_pmdec_corr'))
    D=dict(id=ids,p1=p1,p2=p2,m1=m1,m2=m2,v1=v1,v2=v2,c=c,G=F('phot_g_mean_mag'),col=F('bp_rp'),ruwe=F('ruwe'),plx=F('parallax'),ep=F('parallax_error'),full=np.isin(ids,open(C+'/ids.txt').read().split()))
    ok=np.isfinite(D['m1'])&(D['ruwe']<1.4)&(np.abs(D['plx']-.125)<3*D['ep']+.05)&(np.sqrt((v1+v2)/2)<.25); return {k:v[ok] for k,v in D.items()}
def tracks(D):
    """stream line in place and motion from the main stream only: three rounds, 4th order, -60<phi1<-15, spur side cut at +0.35 deg"""
    T=np.load(L+'/data/track_dr3.npz'); f=lambda x: np.polyval(T['c'],x); c=T['c']; t1,t2=T['t1'],T['t2']; x=D['p1']
    for it in range(6):
        d=D['p2']-np.polyval(c,x) ; a=D['m1']-np.polyval(t1,x); b=D['m2']-np.polyval(t2,x); s1,s2=np.sqrt(D['v1']+.07**2),np.sqrt(D['v2']+.04**2)
        k=(x>-60)&(x<-15)&(np.abs(d)<.35)&(np.abs(a)<2.7*s1)&(np.abs(b)<2.7*s2)&~((x>-46)&(x<-36)&(np.abs(d)>.3))
        c=np.polyfit(x[k],D['p2'][k],5); t1=np.polyfit(x[k],D['m1'][k],5,w=1/s1[k]); t2=np.polyfit(x[k],D['m2'][k],5,w=1/s2[k])
    return c,t1,t2,k
def setup():
    D=load(); c,t1,t2,k=tracks(D); x=D['p1']; D['d']=D['p2']-np.polyval(c,x); D['a']=D['m1']-np.polyval(t1,x); D['b']=D['m2']-np.polyval(t2,x); return D,(c,t1,t2),k
