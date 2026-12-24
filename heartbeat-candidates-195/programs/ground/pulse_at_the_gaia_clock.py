# pulse in the light for the open stars of the 195: own fit as in check2/t_shape.py
import re; s=open('t_shape.py').read(); s=s.replace("exec(open('q_hb.py').read()","exec(open('q_hb.py').read()").replace("exec(open('r2bary.py').read())","exec(open('r2bary.py').read())")
s=s.replace("open('k_cols.py')","open('r3tab.py')")
a,b=s.split("LC={}",1); NEW="NAMES={'1048472611548215552':'TIC 310782830','2160468914684907264':'TIC 233728101','6216935478443823232':'TIC 368638883','1850652891895837824':'TIC 160809775','1950597094415314816':'TIC 160859192','79954497002705024':'TIC 97400184','367741563810397312':'TIC 283424572','2892392575274649344':'TIC 117771474'}\n"
s=a+"LC={}\n"+NEW+b.lstrip()
s=s.replace("exec(open('q_hb.py').read()","exec(open('q_hb.py').read().replace('k_cols.py','r3tab.py')")
exec(compile(s,'g','exec'))
for k,n in NAMES.items():
    r=O[k]; c=Cc[k]; P,T0=F(r['period']),F(r['t_periastron'])+936.875; tl=F(c['t_closest_btjd']); N=np.round((tl-T0)/P); print('  %s light minus Gaia: time %+.3f d (allowed %.3f), period %+.1f errors; strength %s third %s; tide %s; marks %s; status %s; DR3 %s; G %s'%(n,tl-T0-N*P,np.hypot(F(r['t_periastron_error']),N*F(r['period_error'])),(F(c['period_d'])-P)/F(r['period_error']),c['strength_z'],c['third_program_D'],c['tide_shown_by_both'],c['marks'],c['status'],c['gaia_dr3_orbit'],c['G']))
T=tabs('vz/2160468914684907264.tsv')['III/286/allvis'][1]
for a in T: t=F(a['JD']); print('TIC 233728101 APOGEE JD',t,'VHelio',a['VHelio'],'peaks',a['RVcomp1'],a['RVcomp2'],a['RVcomp3'],'SFlag',a['SFlag'],'SNR',a['SNR'],'orbit says',np.round(pred(t,O['2160468914684907264'])[0],1),'+-',np.round(pred_err(t,O['2160468914684907264']),1),'centre',O['2160468914684907264']['center_of_mass_velocity'][:6])
