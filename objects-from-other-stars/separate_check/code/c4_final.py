"""Last table: the paper's eight versions with the law as the forecast sums it (H_r 5 to 23); pairs of changes; Rubin limit for any mix of sizes; what each amendment does. argv: the folder of this release"""
import sys,re,json,numpy as np; B=sys.argv[1]; O=B+'/separate_check/data/'; W=B+'/third_program/data/'; sys.path.insert(0,B+'/separate_check/code'); import c4_laws as L
d=json.load(open(W+'final.json')); H=np.array(d['main']['H']); M=np.array(d['main']['R']); c=np.load(B+'/first_and_second_program/check2/data/composite.npz'); f=d['main']['engel'][0]/96; rr=json.load(open(O+'reach_recur.json'))
V=[('main',M,1.65),('lowered to Engelhardt (/%.2f)'%f,M/f,1.65),('M stars 0.85',M*.85,1.65),('young stars 1.2',M*1.2,1.65),('Amendment 3',np.array(d['amendment3']['R']),1.65),('Amendment 2',np.array(d['amendment2']['R']),1.65),('as frozen, error 2.03',np.array(d['frozen']['R']),2.03),('second program unrepaired',np.interp(H,c['Hs'],c['C']),1.65)]
print('version | expected | none | two or fewer | slope none, two | Rubin limit   [law H_r 5 to 23]')
def show(k,Y,e): x=[L.expect(H,Y,q,hi=23.25) for q in L.QQ]; print('%-34s|'%k,' '.join('%.3g'%v for v in x),'|',' '.join('%.2g'%L.none(v,e) for v in x),'|',' '.join('%.2g'%L.none(v,e,2) for v in x),'| %.2f %.2f |'%(L.slope(H,Y,e,hi=23.25),L.slope(H,Y,e,2,hi=23.25)),' '.join('%.1f'%(L.limit(v,e)*L.DOR[q]) for q,v in zip(L.QQ,x)))
for v in V: show(*v)
print('pairs:'); show('Engelhardt + M stars',M/f*.85,1.65); show('Amendment 3 + M stars',V[4][1]*.85,1.65); show('Amendment 3 + follow-up 2/3',V[4][1]*2/3,1.65); show('Engelhardt + Amendment 3 (both down)',V[4][1]/f,1.65); show('main, error 2.0',M,2.)
N=np.array(rr['reach']['f from fast asteroids']); A=np.array(rr['reach']['f from all asteroids']); show('new route (fast)',N,1.65); show('new route (all) + M stars',A*.85,1.65); print('large ones active, H_r to 23: new route and main, q 3, above 2 km, above 0.8 km:',[(round(L.expect(H,Y,3.,lo=l,hi=23.25),2),round(L.none(L.expect(H,Y,3.,lo=l,hi=23.25)),3)) for Y in (M,N) for l in (17.,19.)])
for k in ('main','frozen'): C0=np.array(d[k]['C0']); print('second program, repaired,',k,'recipe without closure factor: expected to H 25',[round(L.expect(H,C0,q),1) for q in L.QQ])
b={}
for l in open(B+'/first_and_second_program/logs/rubin_base.txt'):
    m=re.match(r'base H ([\d.]+) inert det: .*three nights ([\d.e+]+), four nights ([\d.e+]+)',l)
    if m: b[float(m.group(1))]=(float(m.group(2))*10/3,float(m.group(3))*10/3)
need=next(v for v in np.arange(1,20,.01) if L.none(v)<=.05); print('Rubin limit without any size law: 95%% limit of old finds %.2f times Rubin/old reach, H: main, new route'%need); hs=sorted(h for h in b if 12<=h<=24)
print('   ',{h:tuple(round(need*b[h][0]/np.exp(np.interp(h,H,np.log(Y))),1) for Y in (M,N,V[1][1])) for h in hs}); print('   Dorsey factor over main reach a year, by slope:',[round(L.DOR[q]/10/(L.expect(H,M,q,hi=23.25)/.1/9.18),2) for q in L.QQ])
t=[.75,1.44,5.21]; print('summed chance of the three known objects at their finds with f = 0.36 and 0.25:',[[round(x*g,2) for x in t]+[round(sum(t)*g,2)] for g in (rr['F']['fast'],rr['F']['all'])],'| f from them: three finds %.2f, two by surveys %.2f'%(3/sum(t),2/sum(t))); print('RESULT final done')
