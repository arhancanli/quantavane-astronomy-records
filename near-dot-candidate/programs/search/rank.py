import json,csv,math,collections
from sed import sed,best
M=json.load(open('main_final.json')); D=json.load(open('phot_main.json')); S=sed(D); SM=best(D.get('sm',[])); NS=best(D.get('ns',[])); DE=best(D.get('desi',[])); SP=best(D.get('sdss',[]))
f=lambda x: float(x) if x not in('','NaN','nan',None) else float('nan')
V=json.load(open('viz_main.json')); SIM=collections.defaultdict(list)
for x in json.load(open('simbad_main.json')): SIM[x[0]].append(x[1:])
def near(c):
    O={}
    for x in V.get(c,[]):
        if x['id'] not in O or f(x['_r'])<f(O[x['id']]['_r']): O[x['id']]=x
    return O
MQ,GA,RA,RX,NV,RC=[near(c) for c in('mq','galex','rass','rxs','nvss','racs')]; k=lambda lam: 2.74*(550/lam)**1.4
O=[]
for s,r in M.items():
    if r['final'] not in('STRONG','CAND','NOBP','OTHER'): continue
    q=S.get(s,{}); e=q.get('ebv',float('nan'))
    if e!=e and s in NS: e=f(NS[s]['ebv'])
    if e!=e and s in SM: e=f(SM[s].get('ebmv_sfd'))
    r['ebv']=e; ee=e if e==e else 0
    if r.get('blue') is not None and 'blue' in r: r['blue0']=r['blue']*10**(.4*ee*(k(.66*r['lam'])-k(r['lam'])))
    r['type']=q.get('type',''); g,z=q.get('g',float('nan')),q.get('z',float('nan'))
    if not (g==g and z==z) and s in SM: g,z=[10**(-.4*(f(SM[s][c])-22.5-a*ee)) for c,a in(('g_psf',3.2),('z_psf',1.21))]
    if not (g==g and z==z) and s in NS: g,z=[10**(-.4*(f(NS[s][c])-22.5-a*ee)) if 5<f(NS[s][c])<40 else float('nan') for c,a in(('gmag',3.2),('zmag',1.21))]
    r['opt']=math.log10(z/g*(480/920)**2) if g>0 and z>0 else float('nan'); n=f(GA[s]['NUVmag']) if s in GA else float('nan'); r['uvx']=math.log10(10**(-.4*(n-22.5-7.24*ee))/g*(480/227)**2) if n==n and g>0 else float('nan')
    for c in('W1','W2','W3','W4','J','K','w1z'): r[c]=q.get(c,float('nan'))
    r['xray']=('eRASS %s'%RA[s].get('MLflux1','det') if s in RA else '')+(' 2RXS %s'%RX[s].get('CRate','') if s in RX else ''); r['radio']=('NVSS %s'%NV[s]['S1.4'] if s in NV else '')+(' RACS %s'%RC[s].get('Ftot','det') if s in RC else '')
    r['simbad']='; '.join('%s [%s] z=%s ref=%s'%(x[1],x[4],('%.3f'%x[5] if x[5] is not None else '-'),x[6]) for x in SIM.get(s,[])); r['mq']='%s %s z=%s'%(MQ[s]['Name'],MQ[s]['Type'],MQ[s]['z']) if s in MQ else ''
    r['desi']='z=%s %s hp=%s %s/%s tid=%s'%tuple(DE[s][c] for c in('z','spectype','healpix','survey','program','targetid')) if s in DE else ''; r['sdss']='z=%s %s %s-%s-%s'%tuple(SP[s][c] for c in('z','class','plate','mjd','fiberid')) if s in SP else ''
    comp=r['type'] in('PSF',''); mot=abs(r['pls'])>5 or r['pms']>5; good=r['final'] in('STRONG','CAND'); b0=r.get('blue0',float('nan'))
    r['rank']=1 if good and r['rew']>=900 and b0<=1.15 and comp and not r['xray'] and not mot else 2 if good and 350<=r['rew']<900 and (b0<=.8 or r['opt']>=.05) and r['uvx']>=0 and comp and not r['xray'] and not mot else 3 if good else 4
    O.append(r)
json.dump(O,open('ranked.json','w'))
if __name__=='__main__':
    print(len(O),collections.Counter(r['rank'] for r in O)); kn=lambda r: bool(r['simbad'] or r['mq'] or r['desi'] or r['sdss']); print('known somewhere',sum(map(kn,O)),'with redshift',sum(('z=0' in r['simbad']) or ('z=0' in r['mq']) or bool(r['desi']) or bool(r['sdss']) for r in O)); print('types',collections.Counter(r['type'] for r in O),'ebv',sorted(round(r['ebv'],2) for r in O if r['ebv']==r['ebv'])[::20],'xray',sum(bool(r['xray']) for r in O))
    for r in sorted(O,key=lambda r:(r['rank'],-r['rew'])):
        if r['rank']<=2 or r['rew']>800: print(r['rank'],r['id'],r['known'],r['final'],'%.4f %.4f G%.2f z%.3f rEW%.0f b0=%.2f E=%.2f opt=%.2f uvx=%.2f W12=%.2f W23=%.1f'%(r['ra'],r['dec'],r['G'],r['z'],r['rew'],r.get('blue0',9),r['ebv'],r['opt'],r['uvx'],r['W1']-r['W2'],r['W2']-r['W3']),r['type'],'|',r['simbad'][:60],'|',r['mq'][:45],'|',r['desi'][:16],r['sdss'][:16],r['xray'],r['radio'])
