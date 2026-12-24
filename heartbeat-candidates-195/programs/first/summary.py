"""usage: summary.py OUT.jsonl [LIST.csv] : verdict per star. HB = beats all 40 wrong-period searches (PDC or SAP), best phase of all inside the Gaia window, positive tide, sin2i<=1.15, >=2 passages; 'w ok' = fitted periastron direction agrees with Gaia's RV orbit within 30 deg or 3 sigma"""
import sys,json,csv,numpy as np
Q={}
def verdict(r):
    b=None
    for nm in 'ps':
        p=r.get(nm)
        if not p: continue
        z=p['F']/max(p['rmax'],1e-6); ph=abs(p['dph'])<=p['win']+.5*p['wid']; ph0=p['F']>=.9*p['Fall']; we=float(Q[r['id']]['w_e']) if r['id'] in Q else 10
        ok=p['nab']==0 and z>1.3 and (ph or ph0) and p['S']>0 and p['s2i'] is not None and p['s2i']<1.15 and p['npas']>=2; wok=abs(p['dw'])<max(30,3*we)
        c=dict(ok=ok,z=z,ph=ph,wok=wok,nm=nm,**{k:p[k] for k in('F','S','s2i','dw','dph','win','wid','rms','npas','P','T0','beam','r90')})
        if b is None or (ok and wok,ok,z)>(b['ok'] and b['wok'],b['ok'],b['z']): b=c
    return b
if __name__=='__main__':
    R=[json.loads(l) for l in open(sys.argv[1])]; Q={r['source_id']:r for r in csv.DictReader(open(sys.argv[2]))} if len(sys.argv)>2 else {}
    V=[(r,verdict(r)) for r in R]; n=[r for r,v in V if v is None]; V=[x for x in V if x[1]]; ok=[x for x in V if x[1]['ok']]; good=[x for x in ok if x[1]['wok']]
    print('stars',len(R),'no data',len(n),'| pass',len(ok),'| pass and w agrees',len(good)); 
    for f in (0,1): d=[v['dph'] for r,v in V if v['win']<.12]; 
    print('best phase minus Gaia phase, stars with window<0.12:',len(d),'within 0.05:',sum(abs(x)<.05 for x in d),'(chance',round(.1*len(d),1),')')
    for r,v in sorted(V,key=lambda x:(-(x[1]['ok']+x[1]['wok']*x[1]['ok']),-x[1]['z']))[:int(sys.argv[3]) if len(sys.argv)>3 else 60]:
        print(f"{r['id'][:19]:19s} TIC{r['tic']:>10s} G{r['G']:.1f} P{r['P']:7.3f} e{r['e']:.2f} Sp{r['S_pred']:6.0f} {'HB' if v['ok'] else '--'}{'w' if v['wok'] else ' '} {v['nm']} F{v['F']:7.2f} z{v['z']:6.1f} S{v['S']:7.0f} s2i {v['s2i']} dw{v['dw']:6.1f} dph{v['dph']:6.3f}/{v['win']:.3f} n{v['npas']} rms{v['rms']:.0f} {r['known'][:14]}")
