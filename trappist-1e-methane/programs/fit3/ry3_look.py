import numpy as np,glob,re
AG=np.array([[float(x) for x in l.split()[:3]] for l in open('data/agol/dbf1.txt') if re.match(r'^\d\.0 ',l)])
for v in sorted({f.split('/')[-1][2:10] for f in glob.glob('data/lc/*.npz')}):
    fs=sorted(glob.glob(f'data/lc/jw{v}001_*.npz')); Z=[np.load(f) for f in fs]; t=np.concatenate([z['t'] for z in Z]); o=np.argsort(t); t=t[o]-49999.5; F=np.concatenate([z['F'] for z in Z])[o]
    dt=np.diff(t)*86400; g=np.where(dt>60)[0]; pl=[(int(a),round((c-t[0])*24,2)) for a,_,c in AG if t[0]-.06<c<t[-1]+.06]
    w=np.nansum(F[:,21:91]*np.median(np.concatenate([z['N'] for z in Z]),0)[21:91],1); print(v,'h %.2f'%((t[-1]-t[0])*24),'n',len(t),'dt %.1f'%np.median(dt),'gaps',[(round((t[i]-t[0])*24,2),round(dt[i]/60,1),round((w[i+1:i+60].mean()/w[i-60:i].mean()-1)*1e6)) for i in g if dt[i]>90],'nan',int(np.isnan(F[:,21:91]).sum()),'planets',pl,str(Z[0]['cal']),str(Z[0]['crds']),{str(z['crds']) for z in Z}.__len__())
z=Z[0]; print({k:z[k].shape for k in z.files}, z['ed'][21],z['ed'][91])
