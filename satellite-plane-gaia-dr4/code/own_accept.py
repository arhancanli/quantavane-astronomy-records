"""accept own motions by the dated rule; controls k1, k2; comparison with del Pino's DR4"""
import os,sys;os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))));sys.path.insert(0,'code')   # run from anywhere: python code/own_accept.py
import json,numpy as np
S={d['key']:d for d in json.load(open('data/sample_dr3.json'))}; P=json.load(open('data/pm_dr4_delpino.json')); O={}
for l in open('data/pm_own.jsonl'): r=json.loads(l); O[r['key'],r['rel']]=r
ok=lambda r: r is not None and r['tsS']>25 and r['n50']>=4 and r['dsec']>4 and r['e1']<1
g=[];lit=[];keys=sorted({k for k,_ in O})
for k in keys:
    a,b,d=O.get((k,'gaiadr3')),O.get((k,'gaiadr4')),S[k]
    if ok(b):
        g.append(b)
        if ok(a): g.append(a)
        elif d['pmra']==d['pmra']: g.append(dict(key=k,rel='gaiadr3',pmra=d['pmra'],pmdec=d['pmdec'],e1=d['epmra'],e2=d['epmdec'],rho=d['rho'],lit=True)); lit.append(k)
open('data/pm_own_good.jsonl','w').write('\n'.join(json.dumps(x) for x in g)+'\n')
print('measured',len(keys),'; DR4 accepted',sum(x['rel']=='gaiadr4' for x in g),'; DR3 accepted',sum(x['rel']=='gaiadr3' and not x.get('lit') for x in g),'; published DR3 used for',lit); print('DR4 not accepted:',[k for k in keys if not ok(O.get((k,'gaiadr4')))])
def cmp(nm,L):
    if not L: return
    z=np.array([[(x-a)/np.hypot(e,f),(y-b)/np.hypot(h,i)] for x,y,e,h,a,b,f,i,_ in L]); dx=np.array([[l[0]-l[4],l[1]-l[5]] for l in L]); print('%s: n=%d rms pull %.2f (ra) %.2f (dec), median difference %.4f %.4f mas/yr; largest %s'%(nm,len(L),*np.sqrt((z**2).mean(0)),*np.median(dx,0),[(L[j][8],round(float(np.abs(z[j]).max()),1)) for j in np.argsort(-np.abs(z).max(1))[:4]]))
G={(x['key'],x['rel']):x for x in g if not x.get('lit')}
cmp('k1 own DR3 - published DR3 (errors of both, same stars, so below 1 expected; published error <0.1)',[(x['pmra'],x['pmdec'],x['e1'],x['e2'],S[k]['pmra'],S[k]['pmdec'],S[k]['epmra'],S[k]['epmdec'],k) for (k,r),x in G.items() if r=='gaiadr3' and S[k]['pmra']==S[k]['pmra'] and max(S[k]['epmra'],S[k]['epmdec'])<.1])
cmp('k1b the same with only the published error',[(x['pmra'],x['pmdec'],0,0,S[k]['pmra'],S[k]['pmdec'],np.hypot(S[k]['epmra'],.01),np.hypot(S[k]['epmdec'],.01),k) for (k,r),x in G.items() if r=='gaiadr3' and S[k]['pmra']==S[k]['pmra'] and max(S[k]['epmra'],S[k]['epmdec'])<.1])
cmp('k2 own DR4 - own DR3',[(x['pmra'],x['pmdec'],np.sqrt(max(0,G[k,'gaiadr3']['e1']**2+.023**2-x['e1']**2)),np.sqrt(max(0,G[k,'gaiadr3']['e2']**2+.023**2-x['e2']**2)),G[k,'gaiadr3']['pmra'],G[k,'gaiadr3']['pmdec'],0,0,k) for (k,r),x in G.items() if r=='gaiadr4' and (k,'gaiadr3') in G])
cmp('own DR4 - del Pino DR4 uncorrected (both errors)',[(x['pmra'],x['pmdec'],x['e1'],x['e2'],P[k]['raw'][0],P[k]['raw'][2],P[k]['raw'][1],P[k]['raw'][3],k) for (k,r),x in G.items() if r=='gaiadr4' and k in P])
import csv      # table of all own motions
w=csv.writer(open('data/own_motions.csv','w')); w.writerow('galaxy,release,pmra,e_pmra,pmdec,e_pmdec,corr,stars_above_half,gain_2lnL,second_best_worse_by,accepted,pmra_delpino_uncorrected,e_pmra_delpino,pmdec_delpino_uncorrected,e_pmdec_delpino'.split(','))
for k,rel in sorted(O):
    r=O[k,rel]; p=P[k]['raw'] if rel=='gaiadr4' and k in P else ['']*5; w.writerow([k,rel[-3:],round(r['pmra'],4),round(r['e1'],4),round(r['pmdec'],4),round(r['e2'],4),round(r['rho'],3),r['n50'],round(r['tsS'],1),round(r['dsec'],1),int(ok(r))]+[p[0],p[1],p[2],p[3]])
