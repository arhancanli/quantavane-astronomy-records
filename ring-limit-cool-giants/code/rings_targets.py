import pandas as pd,numpy as np,json
S=pd.read_csv('data/sample.csv'); D=json.load(open('data/tic.json')); toi=pd.read_csv('data/toi.csv')
S['tic']=[int(str(t).replace('TIC','').strip()) if isinstance(t,str) and t.strip() else (int(D[h]['tic']) if h in D else np.nan) for t,h in zip(S.tic_id,S.hostname)]
S['kic']=[D[h]['kic'] if h in D and D[h].get('kic') else np.nan for h in S.hostname]
S['Tm']=[t if t==t else (D[h]['tmag'] if h in D else np.nan) for t,h in zip(S.sy_tmag,S.hostname)]
S['Rs']=S.sr.fillna(S.st_rad); S['Ms']=S.sm.fillna(1.); S['Te']=S.steff.fillna(S.st_teff).fillna(5700)
T0=[];D4=[]
for r in S.itertuples():
    t=r.pl_tranmid if r.pl_tranmid==r.pl_tranmid else r.t0eu; d=r.pl_trandur
    j=toi.index[(toi.tid==r.tic)&(abs(toi.pl_orbper/r.pl_orbper-1)<.02)]
    if len(j) and toi.pl_tranmid[j[0]]==toi.pl_tranmid[j[0]]:
        if not t==t: t=toi.pl_tranmid[j[0]]
        if not d==d: d=toi.pl_trandurh[j[0]]
    if t==t and t<2400000: t=t+2454833 if t<5000 else t+2400000
    T0.append(t); a=(6.6743e-8*1.989e33*r.Ms*(r.pl_orbper*86400)**2/(4*np.pi**2))**(1/3)/(6.957e10*r.Rs); D4.append(d if d==d else 24*r.pl_orbper/np.pi*np.arcsin(min(1,np.sqrt((1+.1*r.R/r.Rs)**2-.1)/a)))
S['T0']=T0;S['T14h']=D4; S['k0']=.10276*S.R/S.Rs
kep=S.kic.notna()&(S.disc_facility.isin(['Kepler','EU','Transiting Exoplanet Survey Satellite (TESS)','Multiple Observatories'])|S.hostname.str.contains('Kep|KOI|KIC'))&S.hostname.str.contains('Kep|KOI|KIC')
S['src']=np.where(kep,'kepler','tess'); n=np.where(S.src=='kepler',1400*.9/S.pl_orbper,np.maximum(1,60/S.pl_orbper)).clip(1)
noise=np.where(S.src=='kepler',np.hypot(18*10**(.2*(S.Tm+.5-12)),12)*np.sqrt(6.),np.hypot(110*10**(.2*(S.Tm-10)*1.05),30.))  # ppm in one hour
S['sn']=S.k0**2*1e6*np.sqrt(n*S.T14h)/noise
ok=S.T0.notna()&S.k0.notna()&(S.k0>.01)&(S.k0<.3)
a=S[ok&(S.kind=='cool')&(S.src=='tess')&(S.Tm<12.5)].sort_values('sn',ascending=False); b=S[ok&(S.kind=='cool')&(S.src=='kepler')].sort_values('sn',ascending=False).head(64); h=S[ok&(S.kind=='hot')&(S.src=='tess')].sort_values('sn',ascending=False).head(36)
T=pd.concat([a,b,h]); T.to_csv('data/targets.csv',index=False); print('cool tess',len(a),'S/N>100:',(a.sn>100).sum(),'cool kepler',len(b),'min S/N %.0f'%b.sn.min(),'hot',len(h),'dropped for no T0',((S.kind=='cool')&S.T0.isna()).sum())
