import io,contextlib
with contextlib.redirect_stdout(io.StringIO()):
    from r5b import *
CUR={'A':([-36.5,-36.3,-35.9,-35.5,-35,-34.1,-32.8,-31.7,-31.0],[.12,.15,.19,.24,.28,.36,.47,.56,.64],[.02,.023,.032,.04,.05,.063,.083,.10,.112]),
 'B':([-36.8,-36.1,-35.6,-35,-34.4,-33.5,-32.5,-31.3,-29.9,-28.8],[.16,.21,.23,.25,.28,.31,.35,.38,.39,.37],[.04,.047,.052,.057,.063,.072,.08,.087,.09,.08]),
 'C':([-36.9,-36.4,-36,-35.5,-34.9,-34.1,-33,-31.8,-30.3,-29.2],[.19,.24,.28,.31,.36,.42,.49,.57,.66,.72],[.04,.05,.06,.07,.08,.10,.12,.15,.19,.24])}
def amp(s,m,fix=None,starts=(0.,1.,.5),data=None):
    a,b=(D['a'],D['b']) if data is None else data; X,Y1,Y2=CUR[m]; s=s[(x[s]<X[-1])&(x[s]>X[0])]; t1,t2=np.interp(x[s],X,Y1),np.interp(x[s],X,Y2); bg=kd(np.array([a[s],b[s]]))/nm; best=None
    def f(p,A):
        l1,l2,lf=p; F=1/(1+np.exp(-lf)); s1,s2=np.exp(l1),np.exp(l2); P,Q,R_=D['v1'][s]+s1**2,D['v2'][s]+s2**2,D['c'][s]; de=P*Q-R_**2; u,v=a[s]-A*t1,b[s]-A*t2; G=np.exp(-.5*(Q*u*u-2*R_*u*v+P*v*v)/de)/2/np.pi/np.sqrt(de); return -np.log(F*G+(1-F)*bg).sum()+.5*((l1-np.log(.08))/.7)**2+.5*((l2-np.log(.05))/.7)**2
    for A0 in ((fix,) if fix is not None else starts):
        for lf in(-1.,.5):
            r=minimize(lambda p:f(p,fix),[np.log(.08),np.log(.05),lf],method='Nelder-Mead',options=dict(maxiter=3000)) if fix is not None else minimize(lambda p:f(p[1:],p[0]),[A0,np.log(.08),np.log(.05),lf],method='Nelder-Mead',options=dict(maxiter=4000))
            if best is None or r.fun<best.fun: best=r
    return best,len(s)
if __name__=='__main__':
    S=np.where(sp&W)[0]
    for m in 'ABC':
        r,n=amp(S,m); r1,_=amp(S,m,1.); r0,_=amp(S,m,0.); z=[amp(rng.choice(S,len(S)),m,starts=(r.x[0],))[0].x[0] for _ in range(60)]; print('printed curve',m,'only where it reaches: stars in window',n,'stream stars %.0f'%(n/(1+np.exp(-r.x[3]))),' amplitude %+.3f +- %.3f'%(r.x[0],np.std(z)),' lnL(0)-lnL(1) %.1f'%(r1.fun-r0.fun))
    print('mirror strip below the stream (d -0.62..-1.3) comoving stars:',(f&(x>-36)&(x<-26.5)&(D['d']<-.62)&(D['d']>-1.3)&(np.abs(D['a'])<.35)&(np.abs(D['b'])<.25)).sum(),' same width above (0.62..1.3):',(sp&(D['d']<1.3)&(np.abs(D['a'])<.35)&(np.abs(D['b'])<.25)).sum(),' 1.3..1.85:',(sp&(D['d']>=1.3)&(np.abs(D['a'])<.35)&(np.abs(D['b'])<.25)).sum())
    # local reference: main stream within 1.5 deg in phi1 of each spur star (no polynomial)
    on=(np.abs(D['d'])<.3)&(np.abs(D['a'])<.35)&(np.abs(D['b'])<.25); co=S[(np.abs(D['a'][S])<np.hypot(.25,2*np.sqrt(D['v1'][S])))&(np.abs(D['b'][S])<np.hypot(.15,2*np.sqrt(D['v2'][S])))]; da=[];db=[];w=[]
    for i in co:
        j=on&(np.abs(x-x[i])<2.); wj=1/(D['v1'][j]+.07**2); p=np.polyfit(x[j]-x[i],D['a'][j],1,w=np.sqrt(wj)); da.append(D['a'][i]-p[1]); wj=1/(D['v2'][j]+.03**2); p=np.polyfit(x[j]-x[i],D['b'][j],1,w=np.sqrt(wj)); db.append(D['b'][i]-p[1])
    da,db=np.array(da),np.array(db); med=lambda a: (np.median(a),np.std([np.median(rng.choice(a,len(a))) for _ in range(500)])); print('local reference, plain median of the',len(co),'comoving spur stars: along %+.3f +- %.3f'%med(da),' across %+.3f +- %.3f'%med(db))
    wm=lambda a,v,s: ((a/(v+s*s)).sum()/(1/(v+s*s)).sum(),(1/(v+s*s)).sum()**-.5); print('  weighted: along %+.3f +- %.3f'%wm(da,D['v1'][co],.08),' across %+.3f +- %.3f'%wm(db,D['v2'][co],.03))
    # injection through the whole chain: 45 real main-stream stars put into the real box emptied of comoving stars
    pool=np.where(on&((x<-45)|(x>-24)))[0]; emp=S[~np.isin(S,co)]
    for m in 'ABC':
        O=[]
        for _ in range(12):
            j=rng.choice(pool,45,replace=False); s=np.r_[j,emp]; a,b,xx=D['a'].copy(),D['b'].copy(),x.copy(); xx[j]=rng.uniform(-36,CUR[m][0][-1],45); a[j]+=np.interp(xx[j],CUR[m][0],CUR[m][1]); b[j]+=np.interp(xx[j],CUR[m][0],CUR[m][2]); x_,x[:]=x.copy(),xx; O.append(amp(s,m,data=(a,b))[0].x[0]); x[:]=x_
        print('injected',m,'comes back with amplitude %.2f +- %.2f'%(np.mean(O),np.std(O)))
    np.savetxt(C+'/spur_clean.txt',np.c_[D['id'][co],x[co].round(3),D['d'][co].round(3),D['G'][co].round(2),da.round(3),db.round(3),np.sqrt(D['v1'][co]).round(3),np.sqrt(D['v2'][co]).round(3)],fmt='%s')
    print('G quartiles of comoving',np.percentile(D['G'][co],[0,25,50,75,100]).round(1),'RESULT done')
