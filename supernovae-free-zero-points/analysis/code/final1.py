import sys,os,json; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from de1 import *
bao=BAO(); O={}
raw={k:load(k) for k in('dov','pp','ppfix','des5','un3','un31')}
def mk(k,sel,own=True):
    z,zh,m,C,g,_=raw[k]; q=sel(g); return SN(z[q],zh[q],m[q],C[np.ix_(q,q)],g[q] if own else 0*g[q])
D=mk('dov',lambda g:g==10); Q=mk('pp',lambda g:g!=10); A=add(D,Q); assert (D.n,Q.n,A.ng)==(1623,1387,20),(D.n,Q.n,A.ng)
hst=lambda g:(g!=10)&~np.isin(g,[100,101,106]); al=lambda g:g>-1
V={'PRIMARY all, telescope by telescope':A,'b Hoyt correction':add(D,mk('ppfix',lambda g:g!=10)),'c DES five-year, old':add(mk('des5',lambda g:g==10),Q),'d no space telescope':add(D,mk('pp',hst)),'e Pantheon+ alone, telescope by telescope':mk('pp',al),
 'half: DES alone':D,'half: all others':Q,'SDSS':mk('pp',lambda g:g==1),'SNLS':mk('pp',lambda g:g==4),'PS1':mk('pp',lambda g:g==15),'DES 3-year in Pantheon+':mk('pp',lambda g:g==10),
 'published Dovekie':mk('dov',al,False),'published DES five-year':mk('des5',al,False),'published Pantheon+':mk('pp',al,False),'published Pantheon+ Hoyt':mk('ppfix',al,False),'published Union3':mk('un3',al,False),'published Union3.1':mk('un31',al,False),
 'Dovekie, telescope by telescope':mk('dov',al),'DES five-year, telescope by telescope':mk('des5',al)}
P={c:Pred(bao,c,n=120000,seed=11,keep=40000) for c in('spa','desi')}
for t,S in V.items(): O[t]=[float(P[c].score(S)[0]) for c in('spa','desi')]; print('%-44s n %4d zero points %2d  S(spa) %+.2f  S(desi) %+.2f'%(t,S.n,S.ng,*O[t]),flush=True)
# f narrower prior
p=P['spa']; th,DM=p.s[1]; k=(th[:,3]>-1.5)&(th[:,3]<.5)&(th[:,4]>-2)&(th[:,4]<1); keep=p.s[1]; p.s[1]=(th[k],DM[k]); O['f']=float(p.score(A)[0]); p.s[1]=keep; print('f narrower priors S %+.2f (share of samples %.2f)'%(O['f'],k.mean()))
a,b=p.mocks(A,2000,seed=77); s=O['PRIMARY all, telescope by telescope'][0]
print('mocks: truth constant P(S<=obs) %.3f P(S>=obs) %.4f median %.2f | truth changing P(S<=obs) %.4f median %.2f | density ratio near obs (+-0.5): constant %d changing %d'%((a<=s).mean(),(a>=s).mean(),np.median(a),(b<=s).mean(),np.median(b),(abs(a-s)<.5).sum(),(abs(b-s)<.5).sum()))
O['mocks']=[a.tolist(),b.tolist()]
for t in('PRIMARY all, telescope by telescope','half: DES alone','half: all others','published Dovekie','published Pantheon+','published Union3.1'):
    for c in('spa','desi'):
        x=fit(bao,c,V[t],0); y=fit(bao,c,V[t],1); d=x[0]-y[0]; O['fit '+c+' '+t]=[d,float(sig(d)),*map(float,y[1])]; print('%-40s %-4s DESI+CMB+SN dchi2 %.2f = %.2f sigma  w0 %.3f wa %.2f'%(t,c,-d,sig(d),y[1][3],y[1][4]),flush=True)
json.dump(O,open(os.path.join(B,'final1.json'),'w')); print('RESULT final1 done',len(V))
