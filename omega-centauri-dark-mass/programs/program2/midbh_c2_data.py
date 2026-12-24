import numpy as np,os
b=os.path.expanduser('WORK/'); o=np.load(b+'data/core105.npz'); KM=4.74047*5.43
x,y=o['x'],o['y']; r=np.hypot(x,y); mu=np.hypot(o['pmra_corrected'],o['pmdec_corrected']); v=mu*KM
et=np.hypot(o['pmra_corrected']*o['pmra_corrected_err'],o['pmdec_corrected']*o['pmdec_corrected_err'])/mu; e=et*KM
col=o['f625w']-o['f814w']; m=o['f814w']; ref=(r>30)&(r<100)&(o['selection_hq_astrometry_and_membership']==1)
g=np.arange(13,26,.5); X=[];Y=[];S=[]
for t in g:
    h=ref&(m>=t)&(m<t+.5)
    if h.sum()>20: q=np.median(col[h]); X.append(t+.25); Y.append(q); S.append(1.48*np.median(abs(col[h]-q)))
dc=abs(col-np.interp(m,X,Y))/np.maximum(np.interp(m,X,S),.02); cmd=dc<4
q=dict(err=et<.194,chi=(o['chi2x']<10)&(o['chi2y']<10),nused=o['nused']>=20,base=o['baseline']>=20,ratio=o['nused']>=.85*o['nfound'],cmd=cmd)
P1=np.logical_and.reduce(list(q.values()))&(r<76)
los=dict(A=(532867,286.05,23.51),B=(475236,233.10,3.32),C=(1422379,148.29,5.43),D=(476492,190.53,10.49),E=(509644,238.81,6.76),H=(509643,279.92,5.89),J=(475234,197.83,5.23),K=(1394577,319.87,9.99),L=(542684,177.58,7.78),F=(476467,232.5,4.0))
