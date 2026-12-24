"""Runs the lane's own third program up to the multiplier (nothing written in its folder) and dumps its tables, weights and nightly chances. argv: the folder of this release"""
import sys,os,numpy as np; I=sys.argv[1]; W=I+'/third_program'; B2=I+'/first_and_second_program/check2'; O=I+'/separate_check/data'; sys.argv=['x',B2,W]; src=open(W+'/code/iso_point_fit.py').read().split("\nCK={}\n")[0]; src='\n'.join(l for l in src.split('\n') if not l.startswith('np.savez(')); assert 'np.save' not in src and 'open(' in src
exec(compile(src,'lane','exec'))
np.savez(O+'/lane_tables.npz',**{'%s_%s_%d'%(n,k,i):x for n,T in (('all',RF),('fast',RFf)) for k,h in T.items() for i,x in enumerate(h)},MM=MM,EF=np.array([EF['ATLAS'],EF['Catalina']]),EFf=np.array([EFf['ATLAS'],EFf['Catalina']]),yrs=yrs)
for lo,v in DB.items(): np.savez(O+'/ln_%g.npz'%lo,J=v['J'],D=v['D'],C=v['C'].astype('i2'),A=v['ATLAS'].astype('f4'),K=v['Catalina'].astype('f4'),w23=v['w'],w25=W25[lo],pop=v['pop'],m=v['m'],fast=v['fast'],mb=v['mb'],real23=real23[lo],act=act[lo],actf=actf[lo],V=v['X'][:,0],om=v['X'][:,1])
for H in HI:
    z=np.load(W+'/data/i_%g.npz'%H); J=z['J'].astype(int); X=z['X'].astype('f8'); m=int(z['n']); r={}
    for sv,u in SV.items(): rng2=np.random.default_rng(int(100*H)); r[sv]=night(X,J,m,u).astype('f4')
    np.savez(O+'/li_%g.npz'%H,A=r['ATLAS'],K=r['Catalina'],mb=belt(X))
np.savez(O+'/cover.npz',n=n.astype('i2'),L=L); print('RESULT dump done %.0f s'%(time.time()-t0))
