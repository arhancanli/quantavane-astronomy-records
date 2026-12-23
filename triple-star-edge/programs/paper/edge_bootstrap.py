"""Bootstrap of the edge of the second program (Mardling and Aarseth 2001 as unit): stars are drawn again with replacement, the edge is fitted again.
args: folder of the second program, file for the results, which samples (a or b), number of draws"""
import sys; O,WHICH,NB=sys.argv[2],sys.argv[3],int(sys.argv[4]); sys.argv=sys.argv[:2]; sys.path.insert(0,sys.argv[1])
from ck2_edge import *
import csv as _c
W=.025
def fitpos(j,fr,starts,maxit=1600):
    u=np.log10(T['Pi'][j]); Po=T['Po'][j]; eo=T['eo'][j]; ei=np.minimum(T['ei'][j],.8); lo=np.log10(Po); L=np.log10(MA01(eo,ei,T['q'][j]))
    s=T['eeo'][j]*(.6/(1+eo)+1.8/(1-eo))/2.3026; w=np.sqrt(W**2+s**2+(T['ePo'][j]/Po/2.303)**2)
    lr=np.log10(1.25) if not fr else np.maximum(np.log10(1.25),np.log10(1+.0015*Po)); H=(lo[:,None]-U[None,:])>(np.ones(len(j))*lr)[:,None]
    bas=lambda v: np.array([(v-1.7),(v-1.7)**2,(v-1.7)**3,(v-1.7)**4]); BU,Bu=bas(U),bas(u); du=U[1]-U[0]; A=(lo[:,None]-U[None,:]-L[:,None])/w[:,None]; a1=(lo-u-L)/w
    def g(p):
        fl=1/(1+np.exp(-np.clip(p[1],-9,2))); a=p[2:]; S=fl+(1-fl)*norm.cdf(A-(p[0]/w)[:,None]); s1=fl+(1-fl)*norm.cdf(a1-p[0]/w); G=np.exp(np.clip(a@BU,-50,50)); Z=(G*S*H).sum(1)*du
        return -(a@Bu+np.log(np.maximum(s1,1e-13))-np.log(Z)).sum()+.002*(a**2).sum()
    b=None
    for p0 in starts:
        r=minimize(g,p0,method='Nelder-Mead',options=dict(maxiter=maxit,xatol=1e-3,fatol=1e-2))
        if b is None or r.fun<b.fun: b=r
    return b
st=pick(T,a_sig=8,strict=1)&(T['eo']<.9); al=pick(T,a_sig=8)&(T['eo']<.9)
S=dict(a=[('strict',st,1),('Pin above 30 d',st&(T['Pi']>30),1),('Pin below 30 d',st&(T['Pi']<30),1)],b=[('without the flag',al,0)]+[('e_out %.1f to %.1f'%(a,b),st&(T['eo']>=a)&(T['eo']<b),1) for a,b in((0,.1),(.1,.2),(.2,.3),(.3,.5),(.5,.9))]+[('all, Pin above 30 d',al&(T['Pi']>30),0),('all, Pin below 30 d',al&(T['Pi']<30),0)],c=[('all, e_out %.1f to %.1f'%(a,b),al&(T['eo']>=a)&(T['eo']<b),0) for a,b in((0,.1),(.1,.2),(.2,.3),(.3,.5),(.5,.9))])[WHICH]
out=open(O,'a'); print('START',flush=True)
for nm,k,fr in S:
    J=np.where(k)[0]; b=fitpos(J,fr,[np.r_[x0,-4.5,0,-1,0,0] for x0 in(-.08,0.,.06)]); rng=np.random.default_rng(77); v=[]
    for n in range(NB):
        r=fitpos(rng.choice(J,len(J)),fr,[b.x,np.r_[b.x[0]+(.05 if n%2 else -.05),-4.5,b.x[2:]]],700); v.append(r.x[0])
    v=np.array(v); out.write('%s;%d;%.4f;%.4f;%.4f;%.4f;%s\n'%(nm,len(J),b.x[0],v.std(),*np.percentile(v,[16,84]),' '.join('%.3f'%z for z in v))); out.flush(); print(nm,len(J),'x0 %.3f +- %.3f'%(b.x[0],v.std()),flush=True)
print('RESULT',flush=True)
