import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from area import *; from scipy.stats import norm
def show(o,cut,rows=((10.,'min',0,False),)):
    for st,sp,kd,fm in rows:
        L=Ly(o,st,cut,sp,kd,fm); q,p=summ(L); print('   cut %g start %g spins %s amplitude %s mass prior %s: change of area %+.0f%% [%+.0f, %+.0f], y %.3f [%.3f %.3f], chance of shrinking %.2e = %.2f sigma; ring loudness %.1f'%(cut,st,sp,('neutral','flat')[kd],('flat ln area','flat Mf')[fm],*(100*np.expm1(q[[1,0,2]])),*q[[1,0,2]],p,norm.isf(p) if p>0 else 99,np.sqrt((o[f'snrR{st:g}']**2).sum())))
if __name__=='__main__':
    for n in sys.argv[1:]:
        fn=f'{HA}/data/on_{n}.npz'
        if not os.path.exists(fn): core.Det.white.__defaults__[0].clear(); d=load(n); o=analyse(d,TG[n]['Mc']*(1+TG[n]['z']),np.random.default_rng(11)); np.savez_compressed(fn,**o)
        z=np.load(fn); o={k:(z[k] if z[k].ndim else float(z[k])) for k in z.files}; P=o['P0']; Mm=mtot(P[:,0],P[:,1]); mf,xf=final(P[:,1],P[:,2]); yg=lnA(Mm*mf,xf)-lnA0(Mm,P[:,1],P[:,2]); a0={c:np.exp(lnA0(mtot(o[f'P{c:g}'][:,0],o[f'P{c:g}'][:,1]),o[f'P{c:g}'][:,1],o[f'P{c:g}'][:,2],'lvk',np.random.default_rng(1)))*16*np.pi*1.476625**2/(1+TG[n]['z'])**2 for c in CUTS}
        print(n,'loudness',o['snr'].round(1),'before the cut',{c:round(o[f'snrP{c:g}'],1) for c in CUTS},'Mf %.1f'%o['Mf'],'relativity expects y %.2f'%np.median(yg),'drift',{c:round(o[f'rh{c:g}'],2) for c in CUTS},'area before in km2 (source frame, LVK spins)',{c:np.quantile(v,[.05,.5,.95]).round(-3) for c,v in a0.items()})
        for c in CUTS: show(o,c,[(s,sp,0,False) for s in (7.,10.,13.) for sp in ('min','lvk')]+[(10.,'lvk',1,True)])
