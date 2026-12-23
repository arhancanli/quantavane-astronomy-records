"""does the two-orbit search lose or invent triples below the wall? real scan times and angles, Gaia-like steps. args: codedir N seed outfile"""
import sys,glob; sys.path.insert(0,sys.argv[1]); from ck2_lib import *; from ck2_orb import *
import time
N=int(sys.argv[2]); rng=np.random.default_rng(int(sys.argv[3])); T=sample(); k=np.where(pick(T,a_sig=8,strict=1)&(T['eo']<.7)&(T['ei']<.7))[0]; pat=[]
for q in sorted(glob.glob(D+'ep/*.npz')):
    t,w,s,psi,pf=transits(np.load(q)['e']); 
    if len(t)>50: pat.append((t,np.maximum(s,.03),psi,pf))
fr=FR(); FT=34.; out=open(sys.argv[4],'a'); print('patterns',len(pat),flush=True)
def TI(a,ci,O,w): c,s=np.cos,np.sin; return a*np.array([c(w)*c(O)-s(w)*s(O)*ci,c(w)*s(O)+s(w)*c(O)*ci,-s(w)*c(O)-c(w)*s(O)*ci,-s(w)*s(O)+c(w)*c(O)*ci])
t0=time.time()
for n in range(N):
    t,s,psi,pf=pat[rng.integers(len(pat))]; jo,ji=rng.choice(k),rng.choice(k); Po=T['Po'][jo]; eo=rng.uniform(0,.6); ei=T['ei'][ji]; q=.35; x=rng.uniform(-.6,.45); R=MA01(eo,ei,q)*10**x
    if R<1.3 or Po/R<4: continue
    Pi=Po/R; sg=np.median(s)*np.sqrt(2/len(t)); ao=T['ao'][jo]/T['eao'][jo]*1.4*sg; ai=T['ai'][ji]/T['eai'][ji]*1.4*sg   # same signal to noise as real stars, up to a constant
    tr=[(1/Po,eo,rng.uniform(0,6.283)),(1/Pi,ei,rng.uniform(0,6.283))]; ci=rng.uniform(-1,1); O=rng.uniform(0,3.14); y=orb(t,psi,*tr[0])@TI(ao,ci,O,rng.uniform(0,6.283))+orb(t,psi,*tr[1])@TI(ai,np.clip(ci+rng.normal()*.1,-1,1),O+rng.normal()*.1,rng.uniform(0,6.283))+rng.normal(0,s)
    z=Star(t,y,s,psi,pf,.003); why='ok'; g=z.pg([],fr); f1=fr[g.argmax()]; p,c1=z.add([],f1); z.setj(0); 
    red=max(1,c1/(len(t)-8)); z.setj(np.median(s)*np.sqrt(red-1)); p,_=z.refine(p); g=z.pg(p,fr); f2=fr[g.argmax()]; P1,P2=1/p[0],1/f2; z.setj(.003); r=(0,0)
    if g.max()<FT: why='no second peak'
    elif abs(P1-P2)/max(P1,P2)<.2: why='too close'
    else:
        b=z.add(p,f2); q_,c2=b
        if len(q_)<6 or c1-c2<20+7*np.log(len(t)): why='BIC'
        else:
            B=z.B(q_)/z.s[:,None]; C=np.linalg.inv(B.T@B); xx=z.lin(z.B(q_))[0]; sig=[cam(*xx[5+4*m:9+4*m])[0]/np.sqrt(np.trace(C[5+4*m:9+4*m,5+4*m:9+4*m])/2) for m in(0,1)]; pr=sorted([(1/q_[0],q_[1]),(1/q_[3],q_[4])]); r=(pr[0][0],pr[1][0])
            if min(sig)<5: why='weak'
            elif abs(r[0]/Pi-1)>.1 or abs(r[1]/Po-1)>.15: why='wrong period'
            elif 1/r[0]-1/r[1]<.0015: why='frequency rule'
            else: why='ok %.3f'%np.log10(r[1]/r[0]/MA01(pr[1][1],0,q))
    out.write('%.3f %.2f %.1f %.1f %.2f %.1f %.1f %s\n'%(x,eo,Pi,Po,R,r[0],r[1],why)); out.flush()
print('RESULT',N,round(time.time()-t0))
