# extracts dfreq,dtau samples per event from the public LVK archive (Zenodo 21454847), reading members one by one; no pickles opened
import tarfile,h5py,io,numpy as np,os,re,sys
H=__file__.rsplit('/code/',1)[0]; os.makedirs(H+'/data/lvk/post',exist_ok=True)
with tarfile.open(H+'/data/lvk/pSEOB.tar.gz','r|gz') as t:
    for m in t:
        if m.name.endswith('README.md'): open(H+'/data/lvk/README.txt','wb').write(t.extractfile(m).read())
        if 'joint_posterior_results/' in m.name and m.name.endswith('.gz'): open(H+'/data/lvk/'+os.path.basename(m.name),'wb').write(t.extractfile(m).read())
        r=re.search(r'pSEOB_(GW\d{6}_\d{6})_Prod0\.h5$',m.name)
        if not r: continue
        fn=H+'/data/lvk/tmp.h5'; f=t.extractfile(m); o=open(fn,'wb')
        while True:
            b=f.read(1<<22)
            if not b: break
            o.write(b)
        o.close()
        with h5py.File(fn,'r') as h:
            for k in h:
                if k in('version','history'): continue
                d=h[k].get('posterior_samples')
                if d is None: continue
                c=d.dtype.names; a=[x for x in c if re.search('omega.?220|domega220|delta_f220|df220',x,re.I)]; b=[x for x in c if re.search('tau.?220|dtau220',x,re.I)]
                snr=[x for x in c if x in('network_optimal_snr','network_matched_filter_snr')]
                s=np.c_[d[a[0]],d[b[0]]] if a and b else None; print(r[1],k,len(d),a[:3],b[:3],snr,None if s is None else np.round(np.percentile(s,[5,50,95],axis=0).T.ravel(),2),flush=True)
                if s is not None: np.savez(f'{H}/data/lvk/post/{r[1]}.npz',s=s.astype(np.float32),snr=np.median(d[snr[0]]) if snr else np.nan)
os.remove(fn)
