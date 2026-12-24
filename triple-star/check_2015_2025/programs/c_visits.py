from r2phot import *; from collections import defaultdict
t=load('star')['t']; M,sM=model_mean(t); np.savez('M_star.npz',t=t,M=M,sM=sM); S=frames('star',M); V=visits(S,M); print('frames',len(t),'visits',len(V['t']),'used frames',V['n'].sum(),'chi2/n quiet %.2f'%np.mean((V['y'][V['quiet']]/V['e'][V['quiet']])**2))
A,e,B,c2,res,k=fit(V); print('all visits: A %.2f+-%.2f (%.1f) B %.2f+-%.2f chi2/dof %.2f'%(A,e,A/e,*B,c2),'residual tails |z|>4:',(abs(res)>4).sum())
clip=np.abs(res)<4.5; print('clipped 4.5:',[round(float(x),2) for x in fit(V,sel=(np.abs((V['y']-V['o']*1.09-V['M'])/V['e'])<4.5))[:2]])
comp={n:frames(n) for n in('comp0','comp1','comp2')}; look={n:dict(zip(s['img'],s['y'])) for n,s in comp.items()}
print('visit list with |M|>0.2%% : t cam n | star - ordinary*1.09 | err | predicted (spread) | zero-ordinary? inner phase | comps mean, same frames')
i=np.where(V['M']<-.002)[0]; i=i[np.argsort(V['t'][i])]
for a in i:
    fr=V['r'][V['id']==a]; cc=[np.nanmean([look[n].get(S['img'][x],np.nan) for x in fr]) for n in comp]
    print('%9.3f %-3s n%d  %+.4f +- %.4f  pred %+.4f (%.4f) ord %+.4f phi %+.3f | comps %+.3f %+.3f %+.3f | q %s'%(V['t'][a],V['cb'][a],V['n'][a],V['y'][a]-1.09*V['o'][a],V['e'][a],V['M'][a],sM[fr].mean(),V['o'][a],inph(V['t'][a]),*cc,sorted(set(S['q'][fr]))))
z=(V['y']-1.09*V['o']-V['M'])/V['e']; j=np.argsort(z)[:12]; print('12 lowest visits of all (z, t, n, M):',[(round(z[x],1),round(V['t'][x],2),int(V['n'][x]),round(V['M'][x],3)) for x in j])
