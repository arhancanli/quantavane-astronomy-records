import csv,os,sys,glob,re,json,numpy as np
from scipy.stats import chi2 as CH
exec(open('r3tab.py').read().split("if __name__")[0]); exec(open('r2bary.py').read())
D='vz/'; F=lambda x:float(x) if x not in('',None,'null') else np.nan
TG={r['key']:r for r in csv.DictReader(open('targets.csv')) if r['group'].startswith('hb')}
PUB='../../../'; CAT={}
for r in csv.DictReader(open(PUB+'heartbeat-candidates-195/candidates_195.csv')): CAT[r['gaia_dr4']]=dict(P=F(r['period_d']),teff=F(r['teff_K']),lst='195',tic=r['tic'],t0=F(r['t_closest_btjd']),name=r['name'])
for r in csv.DictReader(open(PUB+'heartbeat-stars/catalogue.csv')):
    if r['class']=='A' or r['class_version_2']=='A': CAT[r['gaia_dr4_source_id']]=dict(P=F(r['period_d']),teff=F(r['teff_K']),lst='61',tic=r['tic'],t0=F(r['t0_btjd']),name=r['no']+' '+r['name'])
EL=('period','t_periastron','eccentricity','arg_periastron','semi_amplitude_primary','center_of_mass_velocity','semi_amplitude_secondary'); ORB={}
for r in csv.DictReader(open('orbits.csv')):
    k=r['source_id']
    if k not in CAT or r['solution_type'] not in('SB1','AstroSpectroSB1','SB2') or not r['semi_amplitude_primary'] or abs(F(r['period'])/CAT[k]['P']-1)>.002: continue
    if k in ORB and ORB[k]['ty']=='SB1': continue
    q=np.array([F(r[c]) for c in EL]); e=np.array([F(r.get(c+'_error')) for c in EL]); q[1]+=2457936.875; ORB[k]=dict(ty=r['solution_type'],q=q,e=np.nan_to_num(e),flags=r['flags'],gof=F(r['gof']))
def kep(t,q,sh=0.,which=1):
    P,T,e,w,K,g,K2=q; m=2*np.pi*(((t-T)/P-sh)%1); E=m+e*np.sin(m)/(1-np.sin(m+e)+np.sin(m))
    for _ in range(12): E=E-(E-e*np.sin(E)-m)/(1-e*np.cos(E))
    c=(np.cos(E)-e)/(1-e*np.cos(E)); s=np.sqrt(1-e*e)*np.sin(E)/(1-e*np.cos(E)); w=np.radians(w); s1=c*np.cos(w)-s*np.sin(w)+e*np.cos(w); return g+(K if which==1 else -K2)*s1
def berv(jd,ra,dec):
    a,b=np.radians(ra),np.radians(dec); n=np.array([np.cos(b)*np.cos(a),np.cos(b)*np.sin(a),np.sin(b)]); p=lambda x:np.array(earth_xyz(x)); return float((p(jd+.05)-p(jd-.05))@n/.1*1731.457)
def moon(jd): return ((jd-2451550.1)/29.530589)%1
def transit(mjd,ra):
    """UTC (JD) of the transit at LAMOST, 117.58 E, in the night of MJD (UT 10 to 22 h)"""
    jd0=mjd+2400000.5; best=None
    for h in np.arange(9,23,.02):
        jd=jd0+h/24; lst=(280.46061837+360.98564736629*(jd-2451545.0)+117.58)%360; ha=((lst-ra+180)%360)-180
        if best is None or abs(ha)<abs(best[0]): best=(ha,jd)
    return best[1]
FL=dict(APOGEE=(.5,2.5),LMRS=(1.5,4),LLRS=(5,9),GALAH=(.5,2.5),RAVE=(2,5),APSUS=(6,6)); BAD=(3,18,19,20,22)
def read(k):
    """-> usable nights [(survey,jd,v,err,timeerr,snr)], cut nights [(survey,jd,v,reason)], facts"""
    T=tabs(D+k+'.tsv'); ra,dec=F(TG[k]['ra']),F(TG[k]['dec']); U=[];C=[]; sb2=k in ORB and ORB[k]['ty']=='SB2'; vs=[]
    G=lambda t:T.get(t,({},[]))[1]
    for r in G('III/286/catalog'): vs.append(F(r.get('Vsini','')))
    for r in G('V/162/dr11sm'): vs.append(F(r.get('vsinilasp','')))
    for r in G('V/162/dr11sl'): vs.append(F(r.get('vsini','')))
    for r in G('J/other/PASA/42.51/allspec'): vs.append(F(r.get('vsini','')))
    def put(s,jd,v,e,dt,snr,why=''):
        if not why and snr<30 and abs(moon(jd)-.5)<.1016 and abs(v-berv(jd,ra,dec))<10: why='moonlight'
        (C.append((s,jd,v,why)) if why else U.append((s,jd,v,e if e==e else 1.,dt,snr)))
    for r in G('III/286/allvis'):
        v=F(r['VHelio']); f=int(r['SFlag'] or 0); jd=F(r['JD']); sn=F(r['SNR']); b=[x for x in BAD if f>>x&1]
        if not abs(v)<900: C.append(('APOGEE',jd,np.nan,'no velocity')); continue
        put('APSUS' if f>>20&1 else 'APOGEE',jd,v,F(r['e_RV']),.01,sn,'flag '+'+'.join(map(str,b)) if b else 'weak' if sn<20 else 'two peaks' if (int(r['Ncomp'] or 0)>1 and not sb2) else '')
    N={}
    for r in G('V/162/dr11m'): N.setdefault(r['MJD'],{}).setdefault(r['coadd'],[]).append(r)
    for m,h in N.items():
        done=False; why='no velocity'
        for co in('0','1'):
            L=[]; arms=[]
            for r in h.get(co,[]):
                sn=F(r['snr']); v,e,fl=F(r['RVlasp1']),F(r['e_RVlasp1']),r['fRVbr']
                if not abs(v)<900: v,e=F(r['RVbr1']),F(r['e_RVbr1'])
                if not abs(v)<900: continue
                if sn<10: why='weak'; continue
                if fl not in('0',''): why='pipeline flag'; continue
                lm=F(r['LMJM']); L.append((lm/1440-8/24+2400000.5 if lm==lm else np.nan,v,e,sn)); arms.append(F(r['RVb1'])-F(r['RVr1']))
            if L:
                a=np.array(L); jd=np.nanmean(a[:,0]) if np.isfinite(a[:,0]).any() else transit(float(m),ra); arm=np.nanmedian(np.abs(arms)) if np.isfinite(arms).any() else 0; put('LMRS',jd,np.median(a[:,1]),max(np.nanmedian(a[:,2]),1.25*a[:,1].std()/len(a)**.5),.02 if np.isfinite(a[:,0]).any() else .06,np.median(a[:,3]),'arms differ by %.0f'%arm if arm>20 else ''); done=True; break
        if not done: C.append(('LMRS',float(m)+2400001.1,np.nan,why))
    seen=set()
    for t in('V/162/dr11sl','V/162/dr11al'):
        for r in G(t):
            if r['MJD'] in seen: continue
            v,e=(F(r['RV']),F(r['e_RV'])) if t.endswith('sl') else (F(r['z'])*299792.458,3.)
            if not abs(v)<900: continue
            seen.add(r['MJD']); jd=transit(float(r['MJD']),ra); sn=F(r['snrg']); put('LLRS',jd,v,e,.06,sn,'weak' if not sn>=20 else '')
    for r in G('J/other/PASA/42.51/allspec'):
        v=F(r['RVcomp1']); sn=F(r['SNRpxCCD2']); jd=F(r['MJD'])+2400000.5
        if abs(v)<900: put('GALAH',jd,v,F(r['e_RVcomp1']),.02,sn,'weak' if sn<30 else 'two peaks' if int(r['RVcompNr'] or 1)>1 and not sb2 else '')
    for r in G('III/283/ravedr6'):
        v,e,sn=F(r['HRV']),F(r['e_HRV']),F(r['S/N']); y,m,d=map(int,r['Obs.date'].split('-')); h=lambda s:sum(float(x)/60**i for i,x in enumerate(s.split(':'))); import datetime; jd=(datetime.date(y,m,d)-datetime.date(2000,1,1)).days+2451544.5+(h(r['Obs.st'])+h(r['Obs.end']))/48; put('RAVE',jd,v,e,.03,sn,'weak' if sn<20 or e>5 else '')
    vs=[x for x in vs if x==x and x>0]; return U,C,dict(vsini=max(vs) if vs else np.nan)
