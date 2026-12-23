"""check2: visible light of the claims from the raw Gaia DR4 transits (rows read from the bulk mirror), velocities of J195819."""
import json,csv,numpy as np
S='scratch/c2b/'; B='collisions/data/gep.json'; g5=json.load(open(S+'gaia5.json')); J=json.load(open(B)); ID=dict(J195819='2072252760335820928',J085453='5524663853586024832',J184714='4518641122550725504',J201112='2062467901425802368')
def lc(r):
    o=[]
    for x in r:
        t=np.atleast_1d(np.array(x['g_obs_time'],float)); f=lambda k: float(np.nanmean(np.array(x[k],float))) if x[k] is not None else np.nan
        o.append((np.nanmean(t),f('g_flux'),f('g_flux_error'),f('bp_flux'),f('bp_flux_error'),f('rp_flux'),f('rp_flux_error')))
    a=np.array(sorted(o)); t=a[:,0]; a[:,0]=2010+t/365.25 if t.max()<6000 else 2000+(t-2451545)/365.25; return a
if __name__=='__main__':
    print('own read against shared file, J195819: identical', json.dumps(g5['J195819|Photometry/EpochPhotometry'],default=str)[:5000]==json.dumps(J[ID['J195819']],default=str)[:5000]); fig={}
    for n,s in ID.items():
        a=lc(J[s]); a=a[np.isfinite(a[:,1])]; fig[n]=a.tolist(); t=a[:,0]; q=t<{'J195819':2017.6,'J085453':2018.35}.get(n,2016.5); print('##',n,'transits',len(a),'%.2f-%.2f'%(t[0],t[-1]))
        m0=[np.nanmedian(a[q,k]) for k in (1,3,5)]; sc=[1.483*np.nanmedian(abs(a[q,k]/m-1-np.nanmedian(a[q,k]/m-1))) for k,m in zip((1,3,5),m0)]; print('quiet scatter % (G BP RP)',np.round(100*np.array(sc),2),'last part mean flux',np.round(m0,0))
        g=np.where(np.diff(t)>.06)[0]+1
        for seg in np.split(np.arange(len(t)),g):
            z=[(np.nanmean(a[seg,k]/m)-1)*100 for k,m in zip((1,3,5),m0)]; e=[np.nanstd(a[seg,k]/m)*100/np.sqrt(len(seg)) for k,m in zip((1,3,5),m0)]; print('  %.2f n%d  G %+.2f(%.2f) BP %+.2f(%.2f) RP %+.2f(%.2f)'%(t[seg].mean(),len(seg),z[0],e[0],z[1],e[1],z[2],e[2]))
    json.dump(fig,open(S+'gaia_lc.json','w')); r=g5['J195819|Spectroscopy/RvsEpochParametersSingle']; k=[c for c in r[0] if 'rv' in c or 'time' in c or 'vel' in c]; print(k[:14]); 
    for x in sorted(r,key=lambda x:x.get('transit_id',0)): print({c:(round(x[c],2) if isinstance(x[c],float) else x[c]) for c in k[:6]} ) if x is r[0] else None
