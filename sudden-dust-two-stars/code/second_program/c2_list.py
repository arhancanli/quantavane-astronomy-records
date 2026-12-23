"""check2: the sealed list. 42 positions: 5 claims, first star, ASASSN-21qj, 20 quiet stars, 5 variables, 5 neighbour traps, 5 shuffled copies. One Gaia query at a time."""
import sys,csv,io,json,random,time,hashlib,math
sys.path.insert(0,'astronomy-planets/code'); import tapr
S='scratch/c2b/'; H='collisions/'
T='gaiadr4.gaia_source'; C='source_id,ra,dec,pmra,pmdec,parallax,parallax_error,phot_g_mean_mag as g,bp_rp,ruwe,ref_epoch'
def q(s):
    t=tapr.q(s,20000); 
    if t.startswith('ERR'): print(t[:300]); sys.exit(1)
    return list(csv.DictReader(io.StringIO(t)))
cl={'2072252760335820928':'J195819','5524663853586024832':'J085453','4518641122550725504':'J184714','2062467901425802368':'J201112','942553014312992000':'J063105','6055847232492977408':'FIRST','5539970601632026752':'ASASSN21qj'}
R=q(f"select {C} from {T} where source_id in ({','.join(cl)})"); print('claims found',len(R),[ (cl[r['source_id']],r['g'][:5]) for r in R])
L=[dict(r,kind='claim' if i<5 else 'known',name=cl[r['source_id']]) for i,r in enumerate(sorted(R,key=lambda r:list(cl).index(r['source_id'])))]
rnd=random.Random(int.from_bytes(__import__('os').urandom(8),'big'))
for c in L[:5]:
    ra,de,g,b=float(c['ra']),float(c['dec']),float(c['g']),float(c['bp_rp'])
    F=q(f"select {C} from {T} where 1=contains(point('ICRS',ra,dec),circle('ICRS',{ra},{de},0.45)) and phot_g_mean_mag between {g-.35} and {g+.35} and bp_rp between {b-.3} and {b+.3}")
    F=[r for r in F if r['source_id']!=c['source_id'] and math.hypot((float(r['ra'])-ra)*math.cos(math.radians(de)),float(r['dec'])-de)>0.02]; p=rnd.sample(F,4); print(c['name'],'pool',len(F)); L+=[dict(r,kind='quiet',name='q_'+c['name']) for r in p]
# neighbour traps: 3 stars the first program rejected because the light sat on a neighbour, 2 of my own next to strongly variable VarWISE sources
A=[r for r in csv.DictReader(open(H+'candidates.csv'))]; print('dup check',len(A))
for n in ('J202305','J112355','J085450'):
    a=next(r for r in A if r['name'].startswith(n)); r=min(q(f"select {C} from {T} where 1=contains(point('ICRS',ra,dec),circle('ICRS',{a['ra']},{a['dec']},0.0006))"),key=lambda r:float(r['g'] or 99)); L.append(dict(r,kind='neighbour',name=n))
V=[r for r in csv.DictReader(open(H+'data/vw_lpv.csv')) if float(r['w2_amp'] or 0)>0.35 and 7<float(r['w1mag'] or 0)<11]; rnd.shuffle(V); got=0
for k in range(0,120,12):
    w=' or '.join(f"1=contains(point('ICRS',ra,dec),circle('ICRS',{v['ra']},{v['dec']},0.0019))" for v in V[k:k+12]); F=q(f"select {C} from {T} where ({w}) and phot_g_mean_mag<16.5")
    for v in V[k:k+12]:
        f=[(math.hypot((float(r['ra'])-float(v['ra']))*math.cos(math.radians(float(v['dec']))),float(r['dec'])-float(v['dec']))*3600,r) for r in F]; f=[x for x in f if x[0]<6.9]; n=[x for x in f if x[0]>2.8]; m=[x for x in f if x[0]<1.0]
        if n and got<2: L.append(dict(n[0][1],kind='neighbour',name='nb_'+v['designation'][8:15])); got+=1; print('own trap: sep %.1f, variable itself in Gaia %s'%(n[0][0],bool(m)))
    if got>=2: break
W=[r for r in csv.DictReader(open(H+'data/vw_lpv.csv')) if float(r['w2_amp'] or 0)>0.25 and 8<float(r['w1mag'] or 0)<11]; Y=[r for r in csv.DictReader(open(H+'data/vw_yso.csv')) if float(r['w2_amp'] or 0)>0.25 and float(r['w1mag'] or 0)<12]; U=[r for r in csv.DictReader(open(H+'data/vw_cv.csv')) if float(r['w2_amp'] or 0)>0.25 and float(r['w1mag'] or 0)<12]
for P,n in ((W,3),(Y,1),(U,1)):
    while n:
        v=rnd.choice(P); f=q(f"select {C} from {T} where 1=contains(point('ICRS',ra,dec),circle('ICRS',{v['ra']},{v['dec']},0.0004))")
        if f: L.append(dict(min(f,key=lambda r:float(r['g'] or 99)),kind='variable',name='v_'+v['vartype']+'_'+v['designation'][8:15])); n-=1
L+=[dict(r,kind='shuffled',name='s_'+r['name']) for r in L[:5]]; rnd.shuffle(L); print(len(L),'positions')
for i,r in enumerate(L): r['id']='P%02d'%(i+1); r['shift_seed']=rnd.randrange(10**9)
key=json.dumps(L,indent=0); open(S+'KEY_SEALED.json','w').write(key); print('sha256 of the key',hashlib.sha256(key.encode()).hexdigest(),time.ctime())
# all Gaia neighbours within 25 arcsec (used by the position step only)
N={}
for k in range(0,len(L),7):
    w=' or '.join(f"1=contains(point('ICRS',ra,dec),circle('ICRS',{r['ra']},{r['dec']},0.007))" for r in L[k:k+7]); F=q(f"select {C} from {T} where {w}")
    for r in L[k:k+7]: N[r['id']]=[f for f in F if math.hypot((float(f['ra'])-float(r['ra']))*math.cos(math.radians(float(r['dec']))),float(f['dec'])-float(r['dec']))<0.007]
json.dump(N,open(S+'neigh.json','w')); print('RESULT list done, neighbours',sum(map(len,N.values())),time.ctime())
