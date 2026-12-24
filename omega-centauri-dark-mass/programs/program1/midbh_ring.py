import numpy as np,os
from astropy.io import fits
b=os.path.expanduser('WORK/'); o=dict(np.load(b+'data/core105.npz')); 
d=fits.open(b+'data/catsel.fits',memmap=True)[1].data; ID=np.array(d['ID']); print('ID = row+1?',(ID==np.arange(len(ID))+1).all(),(ID==np.arange(len(ID))).all(),ID[:3])
srt=np.argsort(ID); row=srt[np.searchsorted(ID[srt],o['ID'])]
for c in ('selection_hq_f625w','selection_hq_f814w'): o[c]=np.array(d[c])[row]
o['row']=row; np.savez_compressed(b+'data/core105.npz',**o)
r=np.hypot(o['x'],o['y']); q=np.sort(row[r<10]); g=np.diff(q); print('rows R<10: n',len(q),'span',q[0],q[-1]); 
for gap in (200,1000,5000,20000):
    k=np.where(g>gap)[0]; st=np.r_[q[0],q[k+1]]; en=np.r_[q[k],q[-1]]; print('gap',gap,'blocks',len(st),'rows to fetch',(en-st+1).sum())
v=np.hypot(o['pmra_corrected'],o['pmdec_corrected'])*4.74047*5.43
e=np.hypot(o['pmra_corrected']*o['pmra_corrected_err'],o['pmdec_corrected']*o['pmdec_corrected_err'])/np.hypot(o['pmra_corrected'],o['pmdec_corrected'])
P1=(e<.194)&np.isfinite(o['f625w'])&np.isfinite(o['f814w']); ring=(r>30)&(r<100); A=np.pi*9100
m,c=o['f814w'],o['f625w']-o['f814w']; gb=np.arange(13,26,.5); good=ring&(o['selection_hq_astrometry_and_membership']==1)
med=np.array([np.nanmedian(c[good&(m>=x)&(m<x+.5)]) if (good&(m>=x)&(m<x+.5)).sum()>20 else np.nan for x in gb]); sg=np.array([1.48*np.nanmedian(abs(c[good&(m>=x)&(m<x+.5)]-y)) if y==y else np.nan for x,y in zip(gb,med)])
ok=np.isfinite(med); dc=np.abs(c-np.interp(m,gb[ok]+.25,med[ok])); s=np.interp(m,gb[ok]+.25,sg[ok]); CM=dc<np.maximum(4*s,.08)
F6,F8,H=o['selection_hq_f625w']==1,o['selection_hq_f814w']==1,o['selection_hq_astrometry']==1
star=[np.where(o['ID']==i)[0][0] for i in (532867,475236,1422379,476492,509644,476467,510061)]
for n,S in dict(P1=P1,P1_CM=P1&CM,P1_F6=P1&F6,P1_F8=P1&F8,P1_CM_F8=P1&CM&F8,P1_CM_F6orF8=P1&CM&(F6|F8),P1_CM_F6=P1&CM&F6,P1_CM_F6F8=P1&CM&F6&F8,P2=H,P2_CM=H&CM,tight=P1&CM&(e<.1)).items():
    k=S&ring; print('%-14s ring n/arcsec2 %.2f  v>75: %.5f  62-75: %.5f per arcsec2 | A-G'%(n,k.sum()/A,(k&(v>75)).sum()/A,(k&(v>62)&(v<=75)).sum()/A),''.join('ABCDEFG'[i] if S[j] else '-' for i,j in enumerate(star)))
