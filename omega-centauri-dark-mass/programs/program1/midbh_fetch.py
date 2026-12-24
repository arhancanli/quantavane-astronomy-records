import numpy as np,os,subprocess,time
b=os.path.expanduser('WORK/'); W=302; H0=20160; o=dict(np.load(b+'data/core105.npz')); r=np.hypot(o['x'],o['y'])
q=np.sort(o['row'][r<76]); g=np.diff(q); k=np.where(g>10000)[0]; st=np.r_[q[0],q[k+1]]; en=np.r_[q[k],q[-1]]; out={c:np.full(len(r),np.nan) for c in ('chi2x','chi2y','nfound','nused','baseline','pmra_err','pmdec_err','hst_pm_hq_flag','ID2')}
ofs=dict(ID2=(0,'>i8'),pmra_err=(56,'>f8'),pmdec_err=(64,'>f8'),chi2x=(88,'>f8'),chi2y=(96,'>f8'),nfound=(112,'>i8'),nused=(120,'>i8'),baseline=(128,'>f8'),hst_pm_hq_flag=(294,'>i8'))
got=0
for s,e in zip(st,en):
    p=b+'data/blk.bin'; a,z=H0+s*W,H0+(e+1)*W-1
    subprocess.run(['curl','-s','-L','-m','300','-A','python-client','-r','%d-%d'%(a,z),'https://zenodo.org/records/11104046/files/astrometry.fits','-o',p]); d=np.fromfile(p,np.uint8)
    if len(d)!=z-a+1: print('BAD block',s,e,len(d),z-a+1,flush=True); time.sleep(20); continue
    d=d.reshape(-1,W); m=np.where((o['row']>=s)&(o['row']<=e))[0]; got+=len(m)
    for c,(f,t) in ofs.items(): out[c][m]=np.frombuffer(d[o['row'][m]-s][:,f:f+8].tobytes(),t)
    print('block',s,e,'MB %.1f'%(len(d)*W/1e6),'stars',len(m),flush=True); os.remove(p); time.sleep(10)
ok=np.isfinite(out['ID2']); print('RESULT stars filled',ok.sum(),'of',(r<76).sum(),'R<76 filled',(ok&(r<76)).sum(),'ID agree',(out['ID2'][ok]==o['ID'][ok]).all())
o.update(out); np.savez_compressed(b+'data/core105.npz',**o)
