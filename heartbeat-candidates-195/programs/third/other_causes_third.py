import sys,json,csv,collections,numpy as np; H='./'; O=H+'check/'; sys.path.insert(0,O+'code'); from judge import judge
rc={r['id']:r for r in csv.DictReader(open(O+'out/recount.csv'))}; T={r['gaia_dr4']:r for r in csv.DictReader(open(H+'search/table.csv'))}; Q={r['source_id']:r for r in csv.DictReader(open(H+'data/ranked.csv'))}; R={r['id']:r for r in map(json.loads,open(O+'out/runall.jsonl')) if r['k']=='T'}; eye=json.load(open(O+'out/eye_ref.json')); D={(o:=json.loads(l))['id']:o for l in open(H+'search/out/stars.jsonl')}
def m2(K,P,e,M1,s2):
    f=1.0361e-7*K**3*P*(1-e*e)**1.5; s=np.sqrt(s2)
    x=np.linspace(.01,60,60000); g=(x*s)**3/(M1+x)**2; return float(np.interp(f,g,x)) if g[-1]>f else 99.
out=[]
for i,r in R.items():
    v,k,s=judge(r); 
    if k is None: continue
    p=r[k]; q=Q[i]; M1=float(q['M1']); K=float(q['K']); first=float(T[i]['sin2i'])
    g=dict(id=i,tic=rc[i]['tic'],cls=rc[i]['cls_ref'],ref_verdict=v,score=round(s,2),flux=k,D=p['D'],Dfree=p['Dfree'],dw=p['dw'],w_e=round(r['w_e'],1),ref_sin2i=p['s2'],lane_sin2i=first,pp_ppm=p['pp'],look=eye.get('T'+i,''),z=rc[i]['z'],second=rc[i]['second'],pos=rc[i]['pos'],pos_plain=rc[i]['pos_plain'],heat_D=p['heat'],heat_free_D=p['heat_free'],heat_tide_D=p['heat_tide'],tide_minus_heat=round(p['D']-p['heat'],1),tide_beyond_heat=round(p['heat_tide']-p['heat_free'],1),wave_D=p['wave'],half_D=p['half'],double_D=p['double'],spots_D=p['spots_ps'],Pps=p['Pps'],P=float(T[i]['period_d']),e=r['e'],cut_keep=p['cut_keep'],cut_D=p.get('cut_D'),cut_pmax=p.get('cut_pmax'),cut_a=p.get('cut_a'),cut_heat=p.get('cut_heat'),lane_heat=T[i]['fits_heat_without_tide'],m2_90=round(m2(K,r['PG'],r['e'],M1,1.),3),m2_light=round(m2(K,r['PG'],r['e'],M1,max(first,.02)),2),M1=M1,type=q['type'],fill=float(q['fill_peri']),eclipses=len(D[i]['ecl']),status=T[i]['status'])
    out.append(g)
w=csv.DictWriter(open(O+'out/fakes_ref.csv','w'),list(out[0])); w.writeheader(); w.writerows(out)
A=[g for g in out if g['cls']=='A']; print('A',len(A)); n=lambda f: sum(bool(f(g)) for g in A)
print('tide-heat >9:',n(lambda g:g['tide_minus_heat']>9),'between:',n(lambda g:-9<=g['tide_minus_heat']<=9),'heat better by >9:',n(lambda g:g['tide_minus_heat']<-9)); print('tide on top of free heat >9.2:',n(lambda g:g['tide_beyond_heat']>9.2))
H64=[g for g in A if g['lane_heat']=='1']; print('of the first 64: tide better',sum(g['tide_minus_heat']>9 for g in H64),'undecided',sum(abs(g['tide_minus_heat'])<=9 for g in H64),'heat better',sum(g['tide_minus_heat']<-9 for g in H64),'| tide needed on top',sum(g['tide_beyond_heat']>9.2 for g in H64)); print('first says tide (160): heat better in mine',sum(g['tide_minus_heat']<-9 for g in A if g['lane_heat']=='0'),'undecided',sum(abs(g['tide_minus_heat'])<=9 for g in A if g['lane_heat']=='0'))
print('waves better by >9 than tide:',n(lambda g:g['wave_D']-g['D']>9),[(g['tic'],g['D'],g['wave_D'],g['e'],g['lane_sin2i']) for g in A if g['wave_D']-g['D']>9])
print('half better by 9',[(g['tic'],g['D'],g['half_D'],g['P'],g['e']) for g in A if g['half_D']-g['D']>9]); print('double better',[(g['tic'],g['D'],g['double_D'],g['P']) for g in A if g['double_D']-g['D']>9])
print('spots at pseudo-synchronous better',[(g['tic'],g['D'],g['spots_D'],g['Pps'],g['P']) for g in A if g['spots_D']-g['D']>9])
print('conjunctions cut: tested',n(lambda g:g['cut_D'] is not None),'stands',n(lambda g:g['cut_D'] is not None and g['cut_D']>=9 and g['cut_D']>g['cut_pmax']),'fails:',[(g['tic'],g['D'],g['cut_D'],g['cut_pmax'],g['cut_keep'],g['eclipses']) for g in A if not(g['cut_D'] is not None and g['cut_D']>=9 and g['cut_D']>g['cut_pmax'])])
print('median keep',np.median([g['cut_keep'] for g in A]),'cut_a out of .5-2:',[(g['tic'],g['cut_a']) for g in A if g['cut_a'] is not None and not .5<g['cut_a']<2][:20])
low=[g for g in A if g['lane_sin2i']<.25]; print('sin2i<.25:',len(low),'of them first heat',sum(g['lane_heat']=='1' for g in low),'tide-heat>9',sum(g['tide_minus_heat']>9 for g in low)); print('implied companion heavier than star:',n(lambda g:g['m2_light']>g['M1']),'>1.5x',n(lambda g:g['m2_light']>1.5*g['M1']),'SB1 among the >1x',sum(g['m2_light']>g['M1'] and 'SB1' in g['type'] for g in A)); print([(g['tic'],g['lane_sin2i'],g['ref_sin2i'],g['m2_light'],g['M1'],g['tide_minus_heat'],g['type']) for g in low])
