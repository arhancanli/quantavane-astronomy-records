# share_common.py: places of the files, the mean dispersion for all ordinary matter, the input lines of share_fit
# Two files of Connor et al. 2025 are needed for some steps and are NOT part of this package (their repository has no licence text):
#   tng_params_new.npy and frbsample_connor0924.csv from https://github.com/liamconnor/frb_baryon_connor2024
# Put them into the folder external/ beside code/, or name another folder in the variable FRB_EXTERNAL.
import os,csv,subprocess
import numpy as np
from scipy.integrate import quad
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.dirname(HERE)
DATA=os.path.join(ROOT,'data'); LOGS=os.path.join(ROOT,'logs'); FIGS=os.path.join(ROOT,'figures')
EXT=os.environ.get('FRB_EXTERNAL',os.path.join(ROOT,'external')); TMP=os.environ.get('FRB_TMP',os.path.join(ROOT,'tmp')); os.makedirs(TMP,exist_ok=True)
FIT=os.environ.get('FRB_FIT',os.path.join(TMP,'share_fit'))
C,G,MP,MPC=2.99792458e10,6.6743e-8,1.67262192e-24,3.0856776e24
def g_all(z,H0=67.66,Ob=.04897,Om=.3111,fe=.8785):
    """mean dispersion to redshift z if all ordinary matter were diffuse and ionised (Planck 2018; fe = electrons per baryon, helium 24.3 percent by mass)"""
    return 3*C*(H0*1e5/MPC)*Ob/(8*np.pi*G*MP)*fe/(MPC/1e6)*quad(lambda x:(1+x)/np.sqrt(1-Om+Om*(1+x)**3),0,z)[0]
def rows(keep=lambda r:r['used']=='1'):
    return [r for r in csv.DictReader(open(os.path.join(DATA,'bursts.csv'))) if keep(r)]
def simtable():
    from scipy.interpolate import UnivariateSpline
    T=np.load(os.path.join(EXT,'tng_params_new.npy'),allow_pickle=False); Z=[.1,.2,.3,.4,.5,.7,1.,1.5,2,3,4,5]
    sp=[UnivariateSpline(Z,T[:,k],s=0) for k in range(1,6)]; return lambda z:[float(s(z)) for s in sp]   # ln medians (halos, between), widths, correlation
def old_rows():
    """the 59 bursts of the 2025 fit, with the cuts of that paper"""
    o=[]
    for r in csv.DictReader(open(os.path.join(EXT,'frbsample_connor0924.csv'))):
        n=r['TNSname'].replace('FRB','').strip()
        if r['secure_host']!='yes' or r['name'] in {'ada','FRB20190520B','mayra','wilhelm'}: continue
        if float(r['ne2001'])/float(r['dm_opt'])>=.4 or float(r['dm_exgal'])-30<=0 or abs(float(r['redshift']))<=.0125: continue
        o.append(dict(name=n,telescope=r['survey'],redshift=abs(float(r['redshift'])),dispersion=float(r['dm_opt']),disc_ne2001=float(r['ne2001']),search_limit=float(r['dmmax'])))
    return o
def write_list(fn,R,disc='disc_ne2001',sim=False):
    s=simtable() if sim else None
    with open(fn,'w') as f:
        for r in R:
            z=float(r['redshift']); f.write(' '.join([r['name'],r['telescope']]+['%.6g'%float(x) for x in [z,r['dispersion'],r[disc],r['search_limit'],g_all(z)]+(s(z) if s else [])])+'\n')
    return len(R)
def build():
    subprocess.run(['cc','-O3','-ffast-math','-o',FIT,os.path.join(HERE,'share_fit.c'),'-lm'],check=True)
FREE='model=1 amax=1.5 hs=0 hmin=10 hmax=60 Fmin=.1 Fmax=.5'      # share, scatter F 0.1-0.5, host median and width, halo 10-60, host growth 0-1.5: all free
def fit(fn,steps,opt,seed=9):
    return subprocess.run([FIT,fn,'walk',str(steps)]+opt.split()+['seed=%d'%seed],capture_output=True,text=True,check=True).stdout.strip()
