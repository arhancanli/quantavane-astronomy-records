"""ADDED after the opening: number of bodies still needed, the eight one-opposition Rubin-era bodies as a dated forecast, resonance orders."""
sys_argv=['x']; import sys; sys.argv=['x','none']; exec(open('code/extra.py').read().split("if MODE=='a':")[0])
def mk(names,t,n=4000,near=False):
    rng=np.random.default_rng(31); C=[]
    for x in names:
        o=BY[x]; c=cloud(o,finds(excl=x,near=o['jd'] if near else None),rng,n=n); s=np.sin(o['el'][2])/np.sin(SIG); F=lf(t,c[0],c[1],s).astype(np.float32); C.append(dict(n=x,v=c[0],O=c[1],s=s,F=F,norm=np.log(np.exp(F[:,0]).mean(0))))
    return C,rng
print('period ratio to Neptune:',[(x,round((BY[x]['el'][0]/30.07)**1.5,1)) for x in NEW])
for lab,k,kp in (('published strength k 1.75 kp 1.5',1.75,1.5),('strength left by all 19: k 0.75 kp 0.65',.75,.65)):
    t=np.array([[D2(60.),k,D2(95.),kp]]); C,rng=mk(NEW,t); line=[]
    for rep in (1,2,3,4,5,6,8,10,12,16,20,24,32):
        a=world(C,t,rng,1500,rep,False); b=world(C,t,rng,1500,rep,True); line.append((8*rep,)+tuple(round(float(x),2) for x in ((a[1]<-2).mean(),(b[1]>2).mean(),(a[0]<-2).mean(),(b[0]>2).mean())))
    f=lambda i,j: next((l[0] for l in line if min(l[i],l[j])>=.9),None); print(lab,'| bodies for 90 percent beyond 100 to 1 in both worlds: statistic 2',f(1,2),', statistic 1',f(3,4)); print('   ',line[:8])
SA=[o['name'] for o in ALL if 150<o['el'][0]<1000 and o['el'][0]*(1-o['el'][1])>42 and o['arc']<=200 and o['name'][:4]=='2026']
P,ev,L=posterior([BY[x] for x in OLD],[cloud(BY[x],finds(before=J21,excl=x),np.random.default_rng(3),n=20000) for x in OLD]); th=draw(P,500,np.random.default_rng(4))
C,rng=mk(SA,th,n=3000,near=True); A,B=[],[]
for c in C: v,O=real(BY[c['n']]); a,b=score(lf(th,v,O,c['s'])[None],c['norm']); A.append(a[0]);B.append(b[0])
A=np.array(A);B=np.array(B); print('one-opposition bodies, finds of the same 1.5 years: BF1 %.3g BF2 %.3g (no weight)'%(10**(lme(A.sum(0))/Lg),10**(lme(B.sum(0))/Lg)))
a=world(C,th,rng,2000,1,False); b=world(C,th,rng,2000,1,True); print('power of these eight: none <1/10 %.2f %.2f ; planet >10 %.2f %.2f (statistics 1, 2)'%((a[0]<-1).mean(),(a[1]<-1).mean(),(b[0]>1).mean(),(b[1]>1).mean()))
