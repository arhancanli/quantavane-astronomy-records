"""Written after the opening. The first program with the systematic of 5 instead of 3 micro-arcseconds on the shift from the cluster giants and from the cluster Cepheids: shows that the two programs differ by this choice and not by the data."""
import os,sys,json,numpy as np
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'program1')); sys.argv=['h0.py','unblind']
import h0,ceph_fit as cf,ceph_vs_cluster as cc
b,Z=h0.b,h0.Z; n3,a3,_=h0.arrays('dr3'); n4,a4,_=h0.arrays('dr4'); base=cf.fit(b=b,Z=Z,**a3)
t=json.load(open(h0.D+'cluster_zp_dr4.json'))['table'][0]; o=cc.run('dr4',False)['all']
for lab,d,e in (('giants',t[1],t[2]),('own clusters',o[0],o[1])):
    for s in (3.,5.):
        q=cf.fit(b=b,Z=Z,d0=d,sd0=np.hypot(e,s),**a4); sc=max(1,(q[4]/(len(q[5])-2))**.5); row=-5.9034+q[0]-base[0]; sig=np.hypot(q[1]*sc,.01); h=h0.H(row,sig); m=h0.H(row,sig,True)
        print('FIRST PROGRAM, shift from %-12s systematic %.0f uas: M %.3f shift %+.1f +- %.1f | H0 all %.2f +- %.2f | Milky Way alone %.2f +- %.2f'%(lab,s,q[0],q[2],q[3]*sc,h[0],h[1],m[0],m[1]))
