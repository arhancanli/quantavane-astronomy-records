"""Mean corrected parallax of each cluster by the rule (program 1).  python code/cluster_parallax.py dr4|dr3 [FOLDER of the downloads, default data/gaia]
Writes data/plx_dr4.csv (plx_dr3.csv) and, for DR4, data/stars_used.csv.gz. DR3 needs the package gaiadr3-zeropoint. Columns: README."""
import sys,csv,os,math,gzip,numpy as np
from tips_lib import DATA as P
rel=sys.argv[1]; IN=os.path.join(sys.argv[2] if len(sys.argv)>2 else P+'gaia','')
if rel=='dr3':
    from zero_point import zpt; zpt.load_tables()
C=list(csv.DictReader(open(P+'clusters.csv')))
F=lambda R,k: np.array([float(r[k]) if r[k] not in('','null','NaN') else np.nan for r in R])
def wm(x,e,inn,f,sel=None):
    """weighted mean with statistical background subtraction and 4 sigma clipping round the weighted median"""
    w=1/((1.1*e)**2+20.**2); s=np.ones(len(x),bool) if sel is None else sel.copy(); sg=1/np.sqrt(w)
    for _ in range(3):
        i=s&inn; o=np.argsort(x[i]); c=np.cumsum(w[i][o]); m=x[i][o][np.searchsorted(c,c[-1]/2)]; s=s&(abs(x-m)<4*np.hypot(sg,0))
    i=s&inn; b=s&~inn; W=w[i].sum()-f*w[b].sum(); m=((w*x)[i].sum()-f*(w*x)[b].sum())/W
    v=((w*w*((1.1*e)**2+0.))[i].sum()+f*f*(w*w*((1.1*e)**2+(x-m)**2))[b].sum()+((w[i]).sum()>0)*f*(w*w*(x-m)**2)[b].sum())/W**2
    chi=np.sqrt(np.mean(((x[i]-m)/(e[i]))**2)); return m,math.sqrt(v),int(i.sum()),int(b.sum()),f*w[b].sum()/w[i].sum(),chi
out=[];used=[]
for c in C:
    fn=IN+f"mem_{rel}_{c['ngc']}.csv"
    if not os.path.exists(fn): continue
    R=list(csv.DictReader(open(fn))); n=c['ngc']; big=n in('104','5139'); Rf=.7 if big else .5; r0=(5 if big else 2)/60; s0=16 if n=='5139' else 12 if big else 8
    ra,de,p,e,g,nu=[F(R,k) for k in('ra','dec','parallax','parallax_error','phot_g_mean_mag','nu_eff_used_in_astrometry')]; p*=1e3;e*=1e3
    d0=math.radians(float(c['dec'])); rr=np.hypot((ra-float(c['ra']))*np.cos(d0),de-float(c['dec'])); si=s0/4.74/float(c['d_bv'])
    ok=np.isfinite(p)&np.isfinite(nu)&(F(R,'ipd_frac_multi_peak')<=2)&(F(R,'visibility_periods_used')>=10)
    for a in('ra','dec'): ok&=abs(F(R,'pm'+a)-float(c['pm'+a]))<2.5*np.sqrt(si**2+F(R,f'pm{a}_error')**2+.03**2)
    if rel=='dr4':
        ok&=np.array([r['astrometry_origin'].strip('"')=='all_source_astrometry' and r['unreliable_astrometry'].lower()!='true' for r in R])&(F(R,'astrometric_gof_al')<3); z=1e3*F(R,'tentative_parallax_bias')
    else:
        ok&=(F(R,'ruwe')<1.15)&(F(R,'astrometric_params_solved')==31); z=np.full(len(R),np.nan); z[ok]=1e3*np.asarray(zpt.get_zpt(g[ok],nu[ok],np.full(ok.sum(),np.nan),F(R,'ecl_lat')[ok],np.full(ok.sum(),31),_warnings=False))
    ok&=np.isfinite(z); x=p-z; inn=(rr<Rf/2)&(rr>r0); bg=(rr>.7*Rf)&(rr<Rf); ok&=inn|bg; f=((Rf/2)**2-r0**2)/(Rf**2*(1-.49)); q=lambda s: wm(x[ok],e[ok],inn[ok],f,s[ok])
    m=q(ok); used+=[(n,R[i]['source_id'],int(inn[i])) for i in np.where(ok)[0]]; B=g<15.5; cm=np.median(nu[ok&inn]); br=q(B),q(~B); co=q(nu<cm),q(nu>=cm)
    out.append(dict(ngc=n,plx=round(m[0],3),e=round(m[1],3),n=m[2],nb=m[3],fbg=round(m[4],3),chi=round(m[5],3),z=round(np.median(z[ok&inn]),2),bf=round(br[0][0]-br[1][0],2),ebf=round(math.hypot(br[0][1],br[1][1]),2),rb=round(co[0][0]-co[1][0],2),erb=round(math.hypot(co[0][1],co[1][1]),2),rows=len(R)))
w=csv.DictWriter(open(P+f'plx_{rel}.csv','w'),list(out[0])); w.writeheader(); w.writerows(out)
if rel=='dr4':
    with gzip.GzipFile(P+'stars_used.csv.gz','wb',mtime=0) as f: f.write(('ngc,source_id,in_cluster_region\n'+'\n'.join('%s,%s,%d'%u for u in used)+'\n').encode())
A=lambda k: np.array([o[k] for o in out],float)
print(rel,len(out),'clusters; stars used',int(A('n').sum()),'smallest',int(A('n').min()),'| background share median %.3f max %.3f | chi median %.2f | stat error median %.2f max %.2f'%(np.median(A('fbg')),A('fbg').max(),np.median(A('chi')),np.median(A('e')),A('e').max()))
for k,t in(('bf','bright minus faint'),('rb','red minus blue')):
    v,ev=A(k),A('e'+k); W=1/(ev**2+5**2); print('C5',t,'%.2f +- %.2f uas, robust scatter %.1f'%((v*W).sum()/W.sum(),W.sum()**-.5,1.4826*np.median(abs(v-np.median(v)))))
if rel=='dr3':
    v=np.array([1e3*float(c['plx3']) for c in C if c['ngc'] in {o['ngc'] for o in out}]); d=A('plx')-v; print('C3 mine - Vasiliev & Baumgardt: median %.2f robust scatter %.2f'%(np.median(d),1.4826*np.median(abs(d-np.median(d)))),dict(zip([o['ngc'] for o in out],d.round(1))))
else: print('biases used (median per cluster) %.1f to %.1f uas'%(A('z').min(),A('z').max()),' errors of single clusters:',dict(zip([o['ngc'] for o in out],A('e').round(1))))
