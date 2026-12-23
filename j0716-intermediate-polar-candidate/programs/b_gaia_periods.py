"""Do the TESS data show the two periods that Gaia lists for this star? 67.26426697 cycles a day (gaiadr4.vari_short_timescale) and 82.80773 (gaiadr2.vari_short_timescale). Largest half amplitude within 0.05 cycles a day in the five sectors with 200 s frames, beside the clock.
Writes results/b_gaia_periods.json. usage: python b_gaia_periods.py"""
import json,os,sys,numpy as np; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import b_tools as A
L=A.curves(); O={}
for n,f0 in (('Gaia DR4',67.26426697),('Gaia DR2',82.80773)):
    o={}
    for s in (61,87,88,109,110):
        q=L[s]; r=q['r']-A.lin(q['t'],q['r'],[30.063216,60.126432,90.189648],q['w'])[2]; b=[]
        for f in np.arange(f0-.05,f0+.05,.004): c,C,_=A.lin(q['t'],r,[f],q['w']); b.append((np.hypot(c[1],c[2])/abs(np.sinc(f*q['dt'])),np.sqrt(C[1,1])))
        o[s]=[float(v) for v in max(b)]
    O[n]=dict(frequency=f0,minutes=1440/f0,per_sector=o,largest=max(v[0] for v in o.values()),error=float(np.median([v[1] for v in o.values()]))); print(n,O[n],flush=True)
json.dump(O,open(os.path.join(A.H,'..','results','b_gaia_periods.json'),'w'),indent=1); print('RESULT b_gaia_periods',len(O))
