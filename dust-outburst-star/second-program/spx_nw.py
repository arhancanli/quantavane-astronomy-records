"""S06: the same fit with the Gaia stars to the north-west (E -4..-14, N 5..14) also free per half-year. Does the apparent rise stay on S06?"""
import sys; sys.path.insert(0,'./code'); sys.argv=['x']
import numpy as np,io,contextlib
with contextlib.redirect_stdout(io.StringIO()): import spx_plane as m
k=5; D=(m.X-m.X[m.ids[k]])*3600; L=m.ST[k]; J=sorted(set(j for r in L for j in r[6])); nw=[j for j in J if -14<D[j,0]<-4 and 5<D[j,1]<14]; print('near stars used',[(round(float(D[j,0]),1),round(float(D[j,1]),1),round(m.sc['star'][k]['nb2'].get(j,0),2)) for j in J]); print('north-west ones',[(round(float(D[j,0]),1),round(float(D[j,1]),1)) for j in nw])
for wl in ((3.0,3.8),(4.0,5.0)):
    for lab,grp in (('none free',[]),('NW group free',nw),('all neighbours beyond 4 as free as one group',[j for j in J if np.hypot(*D[j])>4])):
        L2=[]
        for r in L:
            c=dict(r[6]); v=m.vis_(r[1]); s=sum((c[j] for j in grp if j in c),np.zeros(len(r[3])))
            if grp and v>0: c[900000+v]=s.astype(np.float32)
            L2.append(r[:6]+(c,)+r[7:])
        # prior for the extra terms is 1, so take it off the data first (their value then means 1 + change)
        L3=[r[:3]+(r[3]+(r[6][900000+m.vis_(r[1])] if 900000+m.vis_(r[1]) in r[6] else 0),)+r[4:] for r in L2]
        o=m.solve(L3,k,wl,sig=.3); F0=m.sc['star'][k]['F%d'%(1 if wl[0]<3.5 else 2)]; f,e=o[0][:3]*F0,o[1][:3]*F0; x=[(j,round(float(o[0][3+o[2].index(j)]-1),2),round(float(o[1][3+o[2].index(j)]),2)) for j in o[2] if j>=900000]; print(wl,lab,'S06 '+' '.join('%.2f+-%.2f'%q for q in zip(f,e)),'last-first %.1f sigma'%((f[2]-f[0])/np.hypot(e[0],e[2])),'chi2 %.0f'%o[4],'group change',x)
