# question 5: which start is right for these loudnesses? noiseless relativity signals (SEOBNRv4, not the waveform of the first program), one tone fitted from X Mf; lean against the noise error; what one tone leaves over
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from cal import *; from before import bank_at,XG
OUT={}; S={}; print('START',time.ctime()); names=N9+['GW250114_082203','GW150914']; X=(3.,5.,7.,8.5,10.,13.,16.,20.); row={}
for n in names:
    p=getpre(n); d=[Det(n,i) for i in ('H1','L1')]; best=(.8,0.); lA,ph=bank_at(*best); Mf=p['M']*seob_f(*best)[0] if False else p['M']*.9525; af=.686; at=np.log(p['M']**2*(1+best[0]**2)/(1+best[0])**2); yt=np.log(Mf**2*(1+s1(af))/2)-at
    for x in X:
        r=Ring(d,p['tp']+x*Mf*MS,round((np.log(Mf**2*(1+s1(af))/2)-.4)/DY)*DY); y=[]; res2=0
        for k,q in enumerate(d):
            tt,_=q.cut(p['tp'][k]-.8,p['tp'][k]+.12); u=(tt-p['tp'][k])/(p['M']*MS); h=lambda t,f=0.: np.exp(np.interp((t-p['tp'][k])/(p['M']*MS),XG,lA,right=-30))*np.cos(np.interp((t-p['tp'][k])/(p['M']*MS),XG,ph)+f); a=p['snr'][k]/np.sqrt(((q.Li(len(tt))@h(tt))**2).sum()); t,_=q.cut(r.t0[k],r.t0[k]+r.dur); y.append(a*(q.Li(len(t))@h(t,.7*k)))
        R=r.r2(y); tot=sum((v**2).sum() for v in y); s=np.where(r.vis,R[0]+R[1],0); k=int(s.argmax()); L=r.like(y); J=plane(L,r.LA,np.random.default_rng(1).normal(at,.02,4000),np.ones(4000)); S.setdefault(x,{})[n]=J; row[n,x]=(np.sqrt(tot),tot-s.max(),yt)
for lab,g in (('nine',N9),('GW250114',names[9:10]),('GW150914',names[10:])):
    for x in X: q,z,l=res(sum(S[x][n] for n in g)); OUT[f'{lab} {x:g}']=dict(truth=np.mean([row[n,x][2] for n in g]),y=q[:3].tolist(),left=np.sqrt(sum(row[n,x][1] for n in g)),ring=np.sqrt(sum(row[n,x][0]**2 for n in g))); print(f'{lab} start {x:4.1f} Mf: noiseless signal gives y {q[1]:+.3f} [{q[0]:+.2f}, {q[2]:+.2f}] (area before known), truth {np.mean([row[n,x][2] for n in g]):+.2f}, lean {q[1]-np.mean([row[n,x][2] for n in g]):+.3f}, half width 1 sigma {(q[2]-q[0])/3.29:.3f}; ring loudness {np.sqrt(sum(row[n,x][0]**2 for n in g)):.1f}; loudness left over by one tone {np.sqrt(sum(row[n,x][1] for n in g)):.2f}; z_B {z:.2f}',flush=True)
json.dump(OUT,open(D+'/starts.json','w'),indent=1,default=float); print('RESULT',len(OUT),time.ctime())
