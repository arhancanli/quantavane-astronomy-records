"""The eight bodies found by Rubin from January to April 2026 that pass the 2021 cut on one season: where they are in 2027, and how sure their direction is now.
Run in the release folder after orbit_fit.py: python programs/second_season.py     (about two minutes)     writes tables/rubin_2026.csv
Elements: JPL small-body database, 23 December 2026 (third_program/data/obj). The errors of a one-season orbit are not given there; we estimate them from
invented positions with the real number of observations spread over the real arc, 0.1 arcsec each. Linear errors, so only a rough guide for the shortest arcs."""
import json,csv,sys,os,re,numpy as np,warnings; warnings.filterwarnings('ignore')
src=open('programs/orbit_fit.py').read().split("if __name__=='__main__':")[0]; exec(src)
a_=open('third_program/code/a.py').read(); exec("from astropy.coordinates import get_body_barycentric_posvel\n"+a_.split('# --- barycentric')[1].split('rng=np.random')[0].split('\n',1)[1].replace('R=np.array','RE=np.array').replace('R@','RE@').replace("mu=0.0","mu_h=0.0").replace('MB=mu*','MB=mu_h*').replace('sqrt(mu/a','sqrt(mu_h/a').replace('sqrt(mu*a','sqrt(mu_h*a'))   # h2b (heliocentric to barycentric elements) and sun
fit3=json.load(open('results/orbit_fit.json')); out=[]
for n in ['2026 BT17','2026 DE92','2026 EW147','2026 EZ127','2026 FA47','2026 HP19','2026 HR22','2026 HZ21']:
    j=json.load(open('third_program/data/obj/%s.json'%n.replace(' ','_')))['orbit']; e={x['name']:float(x['value']) for x in j['elements']}; ep=float(j['epoch']); el=[float(np.ravel(x)[0]) for x in h2b(e['q'],e['e'],e['i'],e['om'],e['w'],e['tp'],ep)[:6]]
    # state at the epoch, equatorial and barycentric
    a,q,ec,i,O,w=el; r_=a*(1-ec*ec); mu=K2*MT; i,O,w=np.radians([i,O,w]); M=None
    q_=e['q']; ah=q_/(1-e['e']); Mh=np.sqrt(mu_h/ah**3)*(ep-e['tp']); E=Mh
    for _ in range(100): E=E-(E-e['e']*np.sin(E)-Mh)/(1-e['e']*np.cos(E))
    i,O,w=np.radians([e['i'],e['om'],e['w']]); P=np.array([np.cos(O)*np.cos(w)-np.sin(O)*np.sin(w)*np.cos(i),np.sin(O)*np.cos(w)+np.cos(O)*np.sin(w)*np.cos(i),np.sin(w)*np.sin(i)]); Q=np.array([-np.cos(O)*np.sin(w)-np.sin(O)*np.cos(w)*np.cos(i),-np.sin(O)*np.sin(w)+np.cos(O)*np.cos(w)*np.cos(i),np.cos(w)*np.sin(i)])
    r=ah*(1-e['e']*np.cos(E)); x=ah*(np.cos(E)-e['e'])*P+ah*np.sqrt(1-e['e']**2)*np.sin(E)*Q; v=np.sqrt(mu_h*ah)/r*(-np.sin(E)*P+np.sqrt(1-e['e']**2)*np.cos(E)*Q); s,sv=sun(ep); x=RX.T@(x+s); v=RX.T@(v+sv)
    F=Field(ep-400,ep+500,20.); k0=2*20
    # invented observations: real number, real arc
    t0,t1=[Time(j[k]).jd for k in ('first_obs','last_obs')]; m=int(j['n_obs_used']); t=np.linspace(t0+.7,t1+.7,m); oo=np.array([observer(k,'X05') for k in t]); X=orbit(F,k0,x[None],v[None],t)[:,0]; 
    for _ in range(2): d=X-oo; rho=np.linalg.norm(d,axis=1); X=orbit(F,k0,x[None],v[None],t+69.2/86400-rho/C)[:,0]
    d=X-oo; ra=np.arctan2(d[:,1],d[:,0]); de=np.arcsin(d[:,2]/np.linalg.norm(d,axis=1)); D=[(t[k],ra[k],de[k],'X05') for k in range(m)]
    try: el2,se,_,_,_=fit(D,np.full(m,.1)); sv_,sa=float(se[6]),float(se[0]); back=float(el2[6])
    except Exception as ex: sv_=sa=back=float('nan'); print(n,'no fit:',ex)
    # place in 2027
    g=np.arange(Time('2026-12-01').jd,Time('2027-08-31').jd,.5); X=orbit(F,k0,x[None],v[None],g)[:,0]; ea=get_body_barycentric('earth',Time(g,format='jd'),ephemeris='builtin').xyz.to_value('au').T; su=get_body_barycentric('sun',Time(g,format='jd'),ephemeris='builtin').xyz.to_value('au').T; d=X-ea; h=su-ea; R_=np.linalg.norm(d,axis=1); el_=np.degrees(np.arccos((d*h).sum(1)/R_/np.linalg.norm(h,axis=1))); y=(RX@d.T).T; z=(RX@h.T).T; dl=(np.degrees(np.arctan2(y[:,1],y[:,0])-np.arctan2(z[:,1],z[:,0])))%360; k=int(np.argmin(np.abs(dl-180))); H=float({p['name']:p['value'] for p in json.load(open('third_program/data/obj/%s.json'%n.replace(' ','_'))).get('phys_par',[])}.get('H','nan')); rh=np.linalg.norm(X-su,axis=1)
    if H!=H:
        A=json.load(open('third_program/data/all.json')); ix={c:u for u,c in enumerate(A['fields'])}; H=[float(r[ix['H']]) for r in A['data'] if n in r[ix['full_name']]][0]
    dn=lambda q: Time(g[q],format='jd').iso[:10]; w0=np.where((el_>100)&(np.arange(len(g))<=k))[0]; lon=(np.degrees(np.arctan2(y[k,1],y[k,0])))%360
    f=fit3.get(n); row=dict(body=n,first_seen=j['first_obs'],last_seen=j['last_obs'],arc_days=j['data_arc'],observations=j['n_obs_used'],a_au=round(el[0],1),q_au=round(el[1],2),incl_deg=round(el[3],2),node_deg=round(el[4],1),varpi_deg=round((el[4]+el[5])%360,1),varpi_error_estimate_deg=round(sv_,1),a_error_estimate_au=round(sa,0),on_2021_side='yes' if 7<=(el[4]+el[5])%360<=118.6 else 'no',season_2027_from=dn(w0[0]) if len(w0) else dn(0),opposition_2027=dn(k),ra_opposition_deg=round(float(np.degrees(np.arctan2(d[k,1],d[k,0]))%360),2),dec_opposition_deg=round(float(np.degrees(np.arcsin(d[k,2]/R_[k]))),2),ecl_longitude_deg=round(float(lon),0),distance_au=round(float(rh[k]),1),magnitude=round(H+5*np.log10(rh[k]*R_[k]),1),varpi_with_archive_positions_deg=round(f['varpi'][0],2) if f else '',a_with_archive_positions_au=round(f['a'][0],1) if f else '')
    out.append(row); print(row['body'],{k:v for k,v in row.items() if k in ('a_au','q_au','varpi_deg','varpi_error_estimate_deg','a_error_estimate_au','season_2027_from','opposition_2027','magnitude','distance_au','ecl_longitude_deg','varpi_with_archive_positions_deg')},'check: fitted back %.1f'%back,flush=True)
with open('tables/rubin_2026.csv','w') as f: w=csv.DictWriter(f,out[0].keys(),lineterminator='\n'); w.writeheader(); w.writerows(out)
print('RESULT',len(out),'bodies')
