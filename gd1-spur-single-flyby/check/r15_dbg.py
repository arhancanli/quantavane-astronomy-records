import io,contextlib
with contextlib.redirect_stdout(io.StringIO()):
    from r14_lag import *
N=600; B=list(A)
for lab,mm in(('no lump',0.),('lump',np.log10(5e6))):
    B[5]=mm; g,e=auth2(B,.01,N); h,e2,s=run(S,w,LOG,B,N,56.,10.,.01,.5); print(lab,'max diff phi1 %.4f phi2 %.4f d %.5f mu1 %.4f'%tuple(np.abs(g[i]-h[i]).max() for i in(0,1,2,3)),' at i=280,300,320,340,360 phi1 auth',g[0][280:361:20].round(2),'mine',h[0][280:361:20].round(2),'\n   dE auth',e[280:361:20].round(0),'mine*',(e2[280:361:20]/KMS**2*1e6).round(0))
for f in(.8,.9,1.,1.1,1.25):
    B[5]=np.log10(5e6*f); h,e2,s=run(S,w,LOG,B,N,56.,10.,.01,.5); o,t=offs(h,e2,np.array([-33.]),(3,92)); print('mine with mass x',f,'along %.3f reach %.1f'%(o[2][0],t))
B=list(A); 
for sg in((1,1),(1,-1),(-1,1),(-1,-1)): C2=list(A); C2[3]*=sg[0]; C2[4]*=sg[1]; h,e2,s=run(S,w,LOG,C2,N,56.,10.,.01,.5); o,t=offs(h,e2,np.array([-33.]),(3,92)); print('mine, sign of vx,vy',sg,'along %.3f across %.3f reach %.1f'%(o[2][0],o[3][0],t))
