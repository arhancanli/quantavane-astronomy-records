import sys; sys.path.insert(0,sys.argv[1]); from ck2_lib import *; from ck2_orb import *
i=sys.argv[2]; d=np.load(D+'ep/%s.npz'%i) if os.path.exists(D+'ep/%s.npz'%i) else None
if d is None:
    from ck2_epochs import parse; e,rd=parse(open(D+'ea_5631.bin','rb').read()); e=np.array(e,float); np.savez(D+'ep/%s.npz'%i,e=e,rd=rd,rv=np.array([(f(r['obs_time_rv']),f(r['radial_velocity']),f(r['radial_velocity_error']),r['rv_validity_flag']=='true') for r in csv.DictReader(open(D+'rv_5631.csv'))]))
else: e=d['e']
t,w,s,psi,pf=transits(e); z=Star(t,w,s,psi,pf); print('transits',z.n,'median err',np.median(s).round(3),'span',t.min().round(),t.max().round()); fr=FR()
T=sample(); j=list(T['id']).index(i); print('published',[round(float(T[c][j]),3) for c in('Pi','Po','ei','eo','ai','ao','ii','io','Oi','Oo','wi','wo','Ti','To','plx')])
z.fitjit([]); print('no orbit: jit %.3f'%z.jit); g=z.pg([],fr); f1=fr[g.argmax()]; print('first period',round(1/f1,1)); p1,c=z.add([],f1); z.fitjit(p1); p1,c=z.refine(p1); L1=z.lnL(p1); print('one orbit: jit %.3f chi2 %.0f'%(z.jit,c),pars(z,p1)[1])
g2=z.pg(p1,fr); o=np.argsort(-g2); pk=[]
for k in o:
    if all(abs(fr[k]-q)>4e-4 for q,_ in pk): pk.append((fr[k],g2[k]))
    if len(pk)==8: break
print('second-orbit peaks (period, gain):',[(round(1/a,1),round(b,1)) for a,b in pk]); r=[]
for a,b in pk[:6]:
    q,c=z.add(p1,a); r.append((z.lnL(q),q))
r.sort(key=lambda x:-x[0]); q=r[0][1]; z.fitjit(q); q,c=z.refine(q); print('two orbits: jit %.3f chi2 %.0f n %d lnL gain over one %.1f'%(z.jit,c,z.n,z.lnL(q)-L1)); x,o,c=pars(z,q); print('plx %.3f'%x[2],[[round(float(v),3) for v in y] for y in o])
for l,qq in r[1:]: print('  next best period',round(1/qq[3],1),'e %.2f'%qq[4],'lnL below best %.1f'%(r[0][0]-l))
