"""omega Centauri: limit from the I-band tip against the distance, formula of Capozzi and Raffelt 2020.  python code/omega_cen.py -> logs/omega_cen.log, data/omega_cen.csv"""
from tips_lib import *
out=open(LOGS+'omega_cen.log','w'); T=[]
def say(*a): s=' '.join(map(str,a)); print(s); out.write(s+'\n')
say('control, four published targets: '+'; '.join(f'{n} {cr(M,e):.2f} (published {p})' for n,M,e,p in(('NGC 4258',-4.027,.055,1.58),('LMC F20',-4.047,.045,1.60),('LMC Y19',-3.958,.046,1.24),('omega Cen',9.635-13.597,.0465,1.29))))
p,e=X['5139']; d4=1e3/(p-2.5); e4=d4*math.hypot(e,5,2)/(p-2.5); s,es,_=shift(ALL,2.5,2,key=BV); db=5.426*10**(.2*s); eb=db*.4605*math.hypot(es,2.17*.047/5.426)
for t,D,E,src in (('as published',5.24,.05,'Baumgardt et al. 2019'),('mean of older distances',5.426,.047,'Baumgardt and Vasiliev 2021'),('the same, moved to the DR4 scale',db,eb,'this work'),('kinematic, 2025',5.494,.061,'Haeberle et al. 2025'),('DR4 parallax alone',d4,e4,'this work')):
    M=9.635-5*math.log10(100*D); a,b=[cr(M,math.hypot(x,2.1715*E/D)) for x in(.041,.0535)]; T.append((t,src,round(D,3),round(E,3),round(M,3),round(a,2),round(b,2))); say(f'{t:34s} D {D:.2f} +- {E:.2f} kpc, M_I {M:.3f}: g13 < {a:.2f} (extinction error 0.035 instead of 0.011: {b:.2f})')
with open(DATA+'omega_cen.csv','w',newline='') as f: w=csv.writer(f); w.writerow('distance,source,d_kpc,e_d_kpc,M_I,g13_limit,g13_limit_larger_extinction_error'.split(',')); w.writerows(T)
