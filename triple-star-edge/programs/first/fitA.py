"""edge fits for sample A gold+strict: three formulas and nature's own R=C(1-e)^-a. """
import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from edgefit import *
V={r['source_id']:r for r in rows(L+'data/val.csv')}; R=[r for r in rows(L+'data/A.csv') if r['gold']=='1' and V.get(r['source_id'],{}).get('strict_sample')=='true']; g=lambda k:np.array([f(r[k]) for r in R]); rng=np.random.default_rng(4)
P1,e1,P2,e2,see=g('Pin'),g('ein'),g('Pout'),g('eout'),g('see'); cls=np.array(['A']*len(R)); k=40.
if __name__=='__main__':
    for nm in ('MA01','V22','EK95'):
        x,s=g('x_'+nm),g('s_'+nm); sh,se=shuffle(P1,e1,P2,e2,cls,rng,name=nm,Pmin=0.)
        F0=Fit(x,s,sh); r=F0.fit(starts=(-.2,-.1,-.05,0,.05,.1)); n0=F0.noedge(); lo,hi=F0.prof(); print('%s n=%d x0=%.3f [%.3f,%.3f] false %.3f gain %.1f | x<-0.05: %d vs %.1f shuffled; -.05-.05 %d vs %.1f; .05-.2 %d vs %.1f; .2-.5 %d vs %.1f; >.5 %d vs %.1f'%(nm,F0.n,r.x[0],lo,hi,1/(1+np.exp(-r.x[3])),n0.fun-r.fun,(x<-.05).sum(),(sh<-.05).sum()/k,((x>=-.05)&(x<.05)).sum(),((sh>=-.05)&(sh<.05)).sum()/k,((x>=.05)&(x<.2)).sum(),((sh>=.05)&(sh<.2)).sum()/k,((x>=.2)&(x<.5)).sum(),((sh>=.2)&(sh<.5)).sum()/k,(x>=.5).sum(),(sh>=.5).sum()/k),flush=True)
        for a,b in ((0,.1),(.1,.2),(.2,.3),(.3,.5),(.5,.95)):
            m=(e2>=a)&(e2<b); ms=(se>=a)&(se<b); Fb=Fit(x[m],s[m],sh[ms]); r=Fb.fit(starts=(-.2,-.1,-.05,0,.05,.1)); n0=Fb.noedge(); lo,hi=Fb.prof(); print('  e_out %.1f-%.1f n=%d (window %d) x0=%.3f [%.3f,%.3f] f=%.3f gain %.1f below edge %d vs %.1f shuffled; lowest five x %s'%(a,b,m.sum(),Fb.n,r.x[0],lo,hi,1/(1+np.exp(-r.x[3])),n0.fun-r.fun,(x[m]<r.x[0]).sum(),(sh[ms]<r.x[0]).sum()/k,np.round(np.sort(x[m])[:5],3)),flush=True)
