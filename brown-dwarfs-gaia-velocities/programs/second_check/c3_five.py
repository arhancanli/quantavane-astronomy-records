# the five stars with a number of Gaia's own lists that the paper calls contradicted: one visit left out, extra scatter free
import sys; sys.path.insert(0,'.')
from c3_lib import *
vis,el,R,T=load(); o=json.load(open('refit.json'))
for n,s in (('ASOI-00054','2052469973468984192'),('ASOI-07920','2391031078485526784'),('ASOI-02359','1463873121044222848'),('BDASOI-00150','66481837433947392'),('BDASOI-01920','841645575191461504')):
    k='A'+s if 'A'+s in o else 'B'+s; t=T[(k[0],s)]; v,jd,e,V=good(vis,t['ap']); e0=e; rng=np.random.default_rng(3); print('##',n,'visit pairs within 15 days, sigma of difference:',[('%.1fd'%(jd[j]-jd[i]),'%.2f'%(V[j]-V[i]),'%.1fs'%(abs(V[j]-V[i])/np.hypot(e[i],e[j]))) for i in range(len(V)) for j in range(i+1,len(V)) if jd[j]-jd[i]<15 and abs(V[j]-V[i])/np.hypot(e[i],e[j])>3][:6])
    def run(h,jit):
        s_=Star(el[(s,t['st'])],jd[h],V[h],np.hypot(e0[h],jit)); best=None
        for sg in(1,-1):
            st,_=s_.starts(sg,rng,6000,4); c,y=s_.fixed(sg,st); 
            if best is None or c<best[0]: cf=s_.free(sg,[(y,1.),(y,2.),(st[1],3.),(np.zeros(s_.d),.5)]); best=(c,cf,sg)
        w=s_.w; c0=((V[h]-(V[h]@w)/w.sum())**2)@w; c,cf,sg=best; m=h.sum(); return 'c0 %.1f c1 %.1f cf %.1f dof %d f %.2f+-%.2f p1 %.0e'%(c0,c,cf[0],m-1,cf[1],cf[2],X2.sf(c,m-1))
    a=np.ones(len(V),bool); print('  all   ',run(a,0)); print('  jit .2',run(a,.2)); print('  jit .4',run(a,.4))
    if len(V)<12:
        for i in range(len(V)): h=a.copy(); h[i]=0; print('  minus',int(jd[i]-2450000),run(h,0))
