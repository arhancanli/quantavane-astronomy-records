# how many foreign orbits describe KOI-7151 (and BD+29 2346) as WELL as its own orbit does, f fixed at 1?
import sys,time; sys.path.insert(0,'.'); from c3_lib import *
vis,el,R,T=load()
for n,s0,lim in (('KOI-7151','2107203009456314496',45),('BD+29 2346','1464103812327049984',35)):
    t=T[('A',s0)]; v,jd,e,V=good(vis,t['ap']); rng=np.random.default_rng(4); w=1/e**2; t0=time.time(); st=Star(el[(s0,t['st'])],jd,V,e); own=min(st.starts(s,rng,3000)[1] for s in(1,-1)); c=[]
    for r in R:
        if r['gaia_dr4']==s0: continue
        u=T[(r['set'],r['gaia_dr4'])]; z=Star(el[(u['sid'],u['st'])],jd,V,e)
        for j in range(4):
            if time.time()-t0>lim: break
            z.mu=z.mu.copy(); z.mu[6]+=rng.uniform(0,z.mu[5]) if j else 0; m=rv(z.mu,jd)[0]; m=m-(m@w)/w.sum()
            if math.sqrt((m*m)@w)<3: continue
            try: c.append(min(z.starts(s,rng,3000)[1] for s in(1,-1)))
            except ValueError: pass
    c=np.array(c); print(n,'own chi2',round(own,1),'visits',len(V),'foreign',len(c),'as good',int((c<=own+1).sum()),'within +4',int((c<=own+4).sum()),'p>1e-3',int((X2.sf(c,len(V)-1)>1e-3).sum()))
print('RESULT swap2')
