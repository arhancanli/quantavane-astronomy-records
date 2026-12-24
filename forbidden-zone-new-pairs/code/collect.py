"""Reads the logs of both programs and writes data/results.json, data/results_by_model.csv and data/pairs.csv. usage: python collect.py [make]   (make: pairs.csv from the fetched samples too)"""
import re,json,csv,sys,os,math
P=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/'; L=lambda n:open(P+f'logs/{n}.log').read()
N=r'([+-]?\d+(?:\.\d+)?(?:e[+-]?\d+)?)'
def g(n,rx,t=None):
    m=re.search(rx.replace('#',N),L(n) if t is None else t); assert m,(n,rx); return [float(x) for x in m.groups()]
def results():
    R={}
    # first program
    R['counts']=g('first_open',r'new events # m1>=28 # m1>=44 # from samples #'); R['A']=g('first_open',r'RESULT A #')[0]; R['count_zone']=g('first_open',r'n50 # n90 # K #'); R['B']=g('first_open',r'RESULT B #')[0]; R['B_one_bell']=g('first_open',r'against one bell #')[0]
    R['A_by_catalogue']=[g('first_open',rf'catalogue {c} nD # A #') for c in('5.0','6.0')]; R['A_without_best']=g('first_open',r' without \S+ A #')[0]; R['B_low']=g('first_open',r'15 to 28 suns: # their B #'); R['edge_first']=g('first_open',r'edge from new events alone, flat prior: median # \(# to #\)'); R['inside_below']=g('first_open',r'heavier inside, lighter below: # of #')
    R['rows']=g('first_rows',r'events # shift .*?middle rows rms # largest #, random rows rms # largest #'); R['A_rows']=g('first_rows',r"'middle': #, 'random': #, 'all': #")
    R['fall_first']=g('first_fall',r'zone against steep fall #, steep fall against no gap #'); R['fall_first_shape']=g('first_fall',r'mean m0 # s # b #'); R['spin_edge_first']=g('first_spin',r'spin change from new events alone: median # \(# to #\)'); R['spread_first']=[g('first_spin',rf'{k} spread of the spins \(bell width\) # \(# to #\)') for k in('28 to 44','44 and more')]
    R['first_other']=dict(waveform=g('first_robust',r'other waveform for ten #')[0],weight_log_flat=g('first_robust',r'flat in the logarithm #')[0],sens0=g('first_robust',r'power 0\.0 #')[0],sens25=g('first_robust',r'power 2\.5 #')[0]); R['old_control']=dict(edge=g('first_old',r'T1a .*?median #, 90% # to #'),A=g('first_old',r'T1b .*?joint #')[0],B=g('first_old',r'T1c .*?joint #')[0])
    # second program
    t=L('second_score'); q=t[t.index('RESULT'):]; R['score']={n:[0.]+g(0,rf'\n  {n}\s+# #',q) for n in('gap','LVK_broken','LVK_broken_gap','pairing')}; R['score_ess']={n:[0.]+g(0,rf'\n{n}\s+m1>=28 \S+ \(ess #\) \| cond m1>=44 \S+ \(ess #\)',t) for n in('gap','nogap','LVK_broken','pairing')}
    R['edge_second']={k:g('second_edge',rf'edge, events >= {k} # \(# to #\)') for k in('28','44')}; e=L('second_edge'); R['fall_new_alone']={k:g(0,r'half-way # \(# to #\), power # \(# to #\)',e[e.index(f'edge, events >= {k}'):]) for k in('28','44')}; R['spin_edge_second']={k:g('second_edge',rf'sensitivity slope {k} : # \(# to #\)') for k in(r'0\.0',r'1\.6')}
    R['fall_old']=g('second_fall',r'smooth fall +on nogap .*?fall_m # \(# to #\), fall_s # \(# to #\)'); m=re.search(r"RESULT against no gap: (\{.*\})",L('second_fall')); R['fall_score']={k:list(v) for k,v in eval(m[1],{}).items()}; R['old_used']=g('second_fall',r'old # PE #'); R['old_control2']=[g('second_fall',rf'control {k} corr with released lnL #')[0] for k in('nogap','gap')]
    R['one_law']={k:v for k,v in eval(re.search(r'RESULT zone against .*?: (\{.*\})',L('second_one_law'))[1],{}).items()}; R['one_law_ess']=g('second_one_law',r'\nq \d+ all \S+ \(ess #\) >=28 \S+ \(ess #\) cond>=44 \S+ \(ess #\)')
    K={}; 
    for l in L('second_robust').split('\n'):
        m=re.match(r'(.{42}) n=(\d+) \| zone\(spin fit\)-nogap (\S+) zone-nogap (\S+) \| zone-pairing (\S+) \| cutoff-pairing\(both without GW231123\) (\S+) \|',l)
        if m: K[m[1].strip()]=[int(m[2])]+[float(m[i]) for i in(4,5)]; R.setdefault('cut_pair',float(m[6]))
    R['choices']=K; R['loo']=g('second_robust',r'leave one out: zone-nogap # to # .*?zone-pairing # to #'); R['three']=g('second_robust',r'without the three most telling .*?: zone-nogap # zone-pairing #'); R['stand']={k:g('second_robust',rf'truth {k} share .*?observed #: # ; zone/no gap >= observed #: #') for k in('gap','pairing')}
    R['spin']={}
    for s in ('0','1.9'):
        t=L(f'second_spin_{s}'); R['spin'][s]={}
        for lo in ('28','15'):
            b=t[t.index(f'=== m1 >= {lo}'):]; b=b[:b.index('RESULT')]; R['spin'][s][lo]={n:g(0,rf'\n  {n} +old lnZ # ess # \| new # ',b)[2] for n in('claim','mass-blind mix','one bell','smooth widening in m1','mix share changes at t','bell to wide at t','change by total mass','width and mean by q')}; R['spin'][s][lo]['share']=g(0,r'mass-blind mix .*?\| f #\(#,#\)',b)
    R['spin_slope']=[g('second_spin_slope',rf'm1 {k}: n \d+ slope of ln sensitivity with chi_eff # \+- #') for k in('25 to 90','25 to 44','44 to 90')]
    R['need']={}
    for l in L('second_need').split('\n'):
        m=re.match(r'truth (\w+) cats (\d+) (zone/pairing|zone/no gap) (.*)',l)
        if m: R['need'][m[1]+' '+m[3]]={'cats':int(m[2]),**{n:[float(x) for x in re.search(rf'n={n} med (\S+) \((\S+),(\S+)\) >3: (\S+) <-3: (\S+)',m[4]).groups()] for n in('20','42','80','160','320')}}
    R['laws']={n:{str(k):g('second_laws',rf'{n} lighter hole from {k} to 113 suns: before the new pairs # \(# to #\), with them # \(# to #\) mean # #') for k in(44,50,55,60)} for n in('gap','pairing','nogap')}; R['laws_ess']=g('second_laws',r'pairing effective draws with the new pairs # of #'); R['ahead_start']=g('second_ahead',r'smooth fit #, effective draws # and #'); R['ahead']={}
    for l in L('second_ahead').split('\n'):
        m=re.match(r'truth (\w+) cats (\d+) (.*)',l)
        if m: R['ahead'][m[1]]={'cats':int(m[2]),**{n:[float(x) for x in re.search(rf'more={n} med (\S+) \((\S+),(\S+)\) >3: (\S+) <-3: (\S+)',m[3]).groups()] for n in('40','80','120','200','320')}}
    R['ahead_seen']={}
    for l in L('third_forecast_seen_masses').split('\n'):
        m=re.match(r'truth (\w+) cats (\d+) (.*)',l)
        if m: R['ahead_seen'][m[1]]={'cats':int(m[2]),**{n:[float(x) for x in re.search(rf'more={n} med (\S+) \((\S+),(\S+)\) >3: (\S+) <-3: (\S+)',m[3]).groups()] for n in('40','80','120','200','320')}}
    R['ends']=g('third_ends',r'ends below 50 suns #, goes on to 75 or more #; zone against those that go on #'); R['third']=[*g('third_main',r'SENS fit zone-none # +zone-smooth #'),*g('third_main',r'edge, far side 113: # \(# to #\)')]
    R['lvk_own']=g('lvk_gap_fit',r'gap_low # # #')
    return R
def table(R):
    c=R['score']; v=lambda n,i:c['gap'][i]-(0 if n=='nogap' else c[n][i]); f=R['fall_score']; ch=R['choices']; sens=[k for k in ch if k.startswith(('sensitivity','heavier mass flat','main'))]; rg=lambda i:(min(ch[k][i] for k in sens),max(ch[k][i] for k in sens)); lv=c['LVK_broken_gap'][1]-c['LVK_broken'][1]
    return [['law without a zone','fitted by','ln odds for the zone, 42 heavy pairs given the heavier masses','lowest over choices','highest over choices','ln odds for the zone, all 107 pairs above 28 suns','remark'],
     ['one power law up to the heavier mass','claim (released)',ch['main'][1],*rg(1),v('nogap',1),'rival of our first rule; same law for the lighter mass as the LVK default'],
     ['LVK default: broken law and two peaks for the heavier mass','claim (released)',v('LVK_broken',2),'','',v('LVK_broken',1),'%.2f if the zone gets the broken law too'%lv],
     ['smooth fall of the lighter mass','second program, old pairs',c['gap'][2]-f['fall'][1],'','',c['gap'][1]-f['fall'][0],'loose fit'],
     ['steep fall of the lighter mass','first program, old pairs',R['fall_first'][0],'','','','first program'],
     ['one law for both holes with a free power of the mass ratio','second program, old pairs',R['one_law']['q'][2],'','',R['one_law']['q'][1],'own chain'],
     ['two broken laws with peaks and a pairing power','claim (released), without GW231123',ch['main'][2],*rg(2),v('pairing',1),'few effective draws for all pairs above 28 suns (%d)'%R['score_ess']['pairing'][1]],
     ['one law for both holes, pure ordering','second program, old pairs',R['one_law']['pure'][2],'','',R['one_law']['pure'][1],'fails']]
if __name__=='__main__':
    R=results(); json.dump(R,open(P+'data/results.json','w'),indent=1); T=table(R); w=csv.writer(open(P+'data/results_by_model.csv','w'),lineterminator='\n'); [w.writerow([('%.2f'%x if isinstance(x,float) else x) for x in r]) for r in T]; print('results',len(R)); [print(*[('%.2f'%x if isinstance(x,float) else x) for x in r],sep=' | ') for r in T]
    if len(sys.argv)>1:
        import numpy as np; W=os.environ.get('FZ_WORK',P+'work')+'/'; E={}
        for e in json.load(open(P+'data/events.json')):
            if e['catalog'] in('GWTC-5.0','GWTC-6.0') and (e['name'] not in E or e['version']>E[e['name']]['version']): E[e['name']]=e
        F={r[0]:r for r in json.load(open(P+'data/first_rows.json'))}; H=np.load(W+'summary/heavy_ln.npz'); hn=[str(x) for x in H['names']]; lme=lambda x:float(x.max()+np.log(np.exp(x-x.max()).mean())); Z={k:{n:lme(H[k][:,i]) for i,n in enumerate(hn)} for k in('gap','nogap','pairing')}
        sp={k:np.load(W+f'summary/spin0.0_28_{k}.npz') for k in('claim','mass-blind_mix','bell_to_wide_at_t')}; sn={str(x):i for i,x in enumerate(sp['claim']['names'])}; out=[]
        for n in sorted(F):
            a=np.load(W+f'pe/{n}.npz'); q=lambda x:['%.1f'%v for v in np.percentile(x,[50,5,95])]; p={k['name']:k['best'] for k in E[n]['default_parameters']}; r=F[n]; hv=len(r)>12; s=[float(sp[k]['ev'][sn[n]]) for k in sp]
            out.append([n,E[n]['catalog'],'%.3g'%p['far'],p['mass_1_source'],p['mass_2_source'],*q(np.maximum(a['m1'],a['m2'])),*q(np.minimum(a['m1'],a['m2'])),*['%.2f'%v for v in np.percentile(a['chi'],[50,5,95])],str(a['wf'])[4:].split(':')[0],int(a['n']),len(a['m1']),int(hv)]+(['%.3f'%r[12],'%.2f'%r[13],'%.2f'%(Z['gap'][n]-Z['nogap'][n]),'%.2f'%(Z['gap'][n]-Z['pairing'][n])] if hv else ['']*4)+['%.2f'%r[11],'%.2f'%(s[0]-s[1]),'%.2f'%(s[2]-s[1])])
        w=csv.writer(open(P+'data/pairs.csv','w'),lineterminator='\n'); w.writerow('event,catalogue,false_alarms_per_year,heavier_listed,lighter_listed,heavier,heavier_05,heavier_95,lighter,lighter_05,lighter_95,chi_eff,chi_eff_05,chi_eff_95,waveform,rows_in_file,rows_read,heavy,chance_lighter_in_zone_if_no_zone,ln_zone_over_no_zone_first,ln_zone_over_no_zone_second,ln_zone_over_smooth_fit_second,ln_spin_claim_over_blind_first,ln_spin_claim_over_blind_second,ln_spin_change_over_blind_second'.split(',')); w.writerows(out)
        np.savez_compressed(P+'data/heavy_ln.npz',names=hn,**{k:H[k].astype(np.float32) for k in('gap','nogap','pairing')}); np.savez_compressed(P+'data/edge.npz',**np.load(W+'summary/edge.npz')); np.savez_compressed(P+'data/first_Z.npz',**{k:np.log(np.load(W+'summary/first_Z.npz')[k]).astype(np.float32) for k in('ZG','ZN')}); print('pairs',len(out),'heavy',sum(o[17] for o in out),os.path.getsize(P+'data/heavy_ln.npz'))
