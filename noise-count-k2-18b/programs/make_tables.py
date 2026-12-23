"""Turns the output files of programs A, B and C into the tables of this release."""
import numpy as np,csv,gzip,glob,os,re,sys
R=os.path.dirname(os.path.abspath(__file__))+'/'; O=R+'../tables/'; PRED=R+'A/'
PL=['K2-18b','TOI-270d','TOI-732c']; CUT={'K2-18b':(5.7,11.9),'TOI-270d':(5.4,11.),'TOI-732c':(5.7,11.9)}; rng=np.random.default_rng(24)
def W(n,head,rows):
    f=gzip.open(O+n,'wt',newline='') if n.endswith('.gz') else open(O+n,'w',newline=''); w=csv.writer(f,lineterminator='\n'); w.writerow(head); c=0
    for r in rows: w.writerow(r); c+=1
    f.close(); print(n,c,'rows',os.path.getsize(O+n)//1000,'kB')
# spectra
SRC={'K2-18b':'2504.12267 fig. 2','TOI-270d':'2607.00950 fig. 2','TOI-732c':'2512.15844 MIRI figure','GJ1214b':'2609.05264 appendix figure','L168-9b':'2609.05264 appendix figure','GJ367b':'2609.05264 appendix figure'}
r=[]
for p in SRC:
    for s in (('JExoRES','JexoPipe') if p in PL else ('one',)):
        for x in list(csv.reader(open(R+f'data/spec_{p}_{s}.csv')))[1:]:
            lo,hi=CUT.get(p,(0,99)); r.append([p,s,x[0],x[1],x[2],x[3],int(lo<=float(x[0])<=hi)])
W('spectra.csv',['planet','reduction','wavelength_um','half_width_um','depth_ppm','error_ppm','used'],r)
# program A
CA=dict(A='quoted',B='flat_truth',C='scaled_to_fit',D='corr0.30',D15='corr0.15',D45='corr0.45',E12='x1.2',E13='x1.3'); rows=[]; real=[]; MA=None
for p in PL:
    q=np.load(R+f'data/real_{p}.npz'); rn=[str(x) for x in q['names']]; L=q['lnB']
    for n,v in zip(rn,L): real.append(['A',p,n,'%.3f'%v[0],'%.3f'%v[1]])
    for c,t in CA.items():
        f=glob.glob(R+f'data/null_{p}_{c}_*.npz'); assert len(f)==1; z=np.load(f[0]); X=z['lnB'].astype(float); nm=[str(x) for x in z['names']]; assert X.shape[1]==156 and np.isfinite(X).all(); m=X.min(0); k=(m>=2).sum(0); d=m[nm.index('Dimethyl sulfide')]
        for i in range(m.shape[1]): rows.append([p,t,i,'%.3f'%m[:,i].max(),k[i],'%.3f'%d[i],'%.3f'%X[0,:,i].max(),'%.3f'%X[1,:,i].max()])
        if p=='K2-18b' and c=='A': MA=(nm,m,np.array([L[rn.index(n)].min() for n in nm]))
W('fakes_program_A.csv.gz',['planet','case','fake','best_lnB','number_ge2','DMS_lnB','best_JExoRES_alone','best_JexoPipe_alone'],rows)
# program B
sys.path.insert(0,R+'B'); from ref_life import M25
rows=[]; MB=None; PB=PL+['GJ1214b','L168-9b','GJ367b']
for v in ('gas','flat','slope'):
    for p in PB:
        f=R+f'B/lab/run_{p}_{v}.npz'
        if not os.path.exists(f): continue
        q=np.load(f); o=q['o']; nm=[str(x) for x in q['names']]; K=int(q['K']); keep=[i for i,n in enumerate(nm) if n!='DMS (authors figure)']; o=o[:,:,keep]; nm=['DMS' if nm[i].startswith('DMS') else nm[i] for i in keep]; m=o.min(1).astype(float); d=nm.index('DMS'); g=[i for i,n in enumerate(nm) if n in M25 or n=='DMS']
        if v=='gas':
            for j,n in enumerate(nm): real.append(['B',p,n,'%.3f'%o[0,0,j,0],'%.3f'%o[0,-1,j,0]])
        rows.append([p,v,'real','','%.3f'%m[0,:,0].max(),'%.3f'%m[0,d,0],'%.3f'%m[0,g,0].max(),'%.3f'%m[1,:,0].max()])
        for i,a in enumerate([str(x) for x in q['nulls']]):
            for k in range(K): c=1+i*K+k; rows.append([p,v,a,k,'%.3f'%m[0,:,c].max(),'%.3f'%m[0,d,c],'%.3f'%m[0,g,c].max(),'%.3f'%m[1,:,c].max()])
        if v=='gas' and p=='K2-18b': MB=(nm,m[0,:,1:1+K],m[0,:,0]); print('gases of the 2025 paper',len(g),[nm[i] for i in g])
W('fakes_program_B.csv.gz',['planet','baseline','case','fake','best_lnB','DMS_lnB','best16_lnB','best_chi2_gain'],rows)
W('real_lnB.csv',['program','planet','molecule','lnB_JExoRES','lnB_JexoPipe'],real)
for t,(nm,m,rr) in (('A',MA),('B',MB)): W(f'k218b_all_molecules_{t}.csv.gz',['molecule','real']+['f%d'%i for i in range(m.shape[1])],([n,'%.2f'%rr[j]]+['%.2f'%x for x in m[j]] for j,n in enumerate(nm)))
# DMS alone
a=re.findall(r'null (\S+) DMS real (\S+) \| DMS alone \S+ \(\S+ sigma one-sided, (\d+) hits',open(R+'data/life_dms.log').read()); rows=[['A',{'A':'quoted','C':'scaled_to_fit','D':'corr0.30','E12':'x1.2'}[c],b,h,100000] for c,b,h in a]
for v in ('gas','flat','slope'):
    q=np.load(R+f'B/lab/run_K2-18b_{v}_dms.npz'); j=[str(x) for x in q['names']].index('DMS (own chart)'); K=int(q['K'])
    for st,sn in ((0,''),(1,', chi2 gain')):
        m=q['o'][st].min(0)[j]
        for i,c in enumerate(q['nulls']): rows.append(['B'+('' if v=='gas' else ' '+v)+sn,str(c),'%.3f'%m[0],int((m[1+i*K:1+(i+1)*K]>=m[0]).sum()),K])
W('dms_alone.csv',['program','case','real_value','hits','fakes'],rows)
# size of the library: DMS plus n random others
rows=[]
for t,(nm,m,rr) in (('A',MA),('B',MB)):
    d=[i for i,n in enumerate(nm) if n in('DMS','Dimethyl sulfide')][0]; oth=[i for i in range(len(nm)) if i!=d]; H=(m>=rr[d]); 
    for n in (1,5,10,15,20,30,40,60,80,110,len(oth)): rows.append([t,n+1,'%.5f'%np.mean([(H[d]|H[rng.choice(oth,n,replace=False)].any(0)).mean() for _ in range(60 if n<len(oth) else 1)])])
W('library_size.csv',['program','molecules','chance'],rows)
for t in 'AB':
    q=np.array([[float(x[1]),float(x[2])] for x in rows if x[0]==t and float(x[1])>=40]); 
    for k in (2,3,5): c=np.polyfit(np.log(q[-k:,0]),np.log(q[-k:,1]),1); print('extrapolated to 661',t,k,'slope %.2f'%c[0],'%.3f'%np.exp(np.polyval(c,np.log(661))))
# telescope time
rows=[]; T=None
for l in open(R+'data/life_inj.log'):
    x=re.search(r'at (\d+) K',l); T=int(x[1]) if x else T; x=re.match(r'visits +(\d+).*both: (\S+)',l)
    if x: rows.append(['A',T,int(x[1]),x[2]])
for l in open(R+'B/ref_misc.log'):
    x=re.match(r'T (\d+) K',l)
    if x: rows+= [['B',int(x[1]),int(n),c] for n,c in re.findall(r'\((\d+), ([\d.]+)\)',l)]
W('visits.csv',['program','temperature_K','visits','chance_lnB_ge2_in_both'],rows)
# reductions of the same light
rows=[]
for l in open(R+'B/ref_noise2.log'):
    x=re.match(r'(\S+) (\S+) team scatter\^2 = (\S+) .*lag-1 (\S+), white after rebinning (\S+) .*median (\S+) \| .*median (\S+)',l)
    if x: rows.append(list(x.groups()))
W('reductions_K2-18b.csv',['cambridge_reduction','other_reduction','difference_variance_over_quoted','lag1','lag1_expected_white','other_error_over_quoted','other_error_plus_scatter_over_quoted'],rows)
# prediction
if os.path.exists(PRED+'pred3_21.csv') and os.path.exists(PRED+'pred_ref.npz'):
    rows=[['A',a,b,'three',c,d] for a,b,c,d in list(csv.reader(open(PRED+'pred3_21.csv')))[1:]]; W('prediction_three_gases_A.csv.gz',['program','truth','error_scale','what','best3_lnB_both','best3_lnB_JExoRES_alone'],rows)
    rows=[]
    for t,fs in (('A',['pred_11.npz','pred_12.npz']),('B',['pred_ref.npz'])):
        for f in fs:
            q=np.load(PRED+f); nm=[str(x) for x in q['names']]; G=[nm.index(g) for g in('Isobutene','Methacrylonitrile','Benzonitrile')]; K=int(q['K'])
            for i in range(2*K): rows.append([t,'noise' if i<K else 'real','%.3f'%q['r'][i],'%.3f'%q['one'][G,i].max(),'%.3f'%q['one'][:,i].max(),int((q['one'][:,i]>=2).sum()),'%.3f'%q['both'][:,i].max()])
    W('prediction_full_search.csv.gz',['program','truth','correlation_with_first_visit','best3_lnB','best_of_all_lnB','number_ge2','best_of_all_two_visits_averaged'],rows)
