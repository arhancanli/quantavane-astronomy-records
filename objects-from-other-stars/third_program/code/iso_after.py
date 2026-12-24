"""Computed AFTER the main table was seen: what changes if a choice was wrong. argv: own folder, folder of the second program"""
import sys,json,csv,os,re,numpy as np; from scipy.stats import norm,poisson; from scipy.optimize import brentq
W,B2=sys.argv[1:3]; d=json.load(open(W+'/data/final.json')); H=np.array(d['main']['H']); R=np.array(d['main']['R']); err=1.65; QQ=(2.5,2.8,3.,3.5,4.); D={2.5:514,2.8:244,3.:168,3.5:87.1,4.:58.6}
LO,HI_=5.25,23.25; Hz=np.arange(5,25,.01)+.005; u=(np.arange(4000)+.5)/4000
def fold(Y,q,n=.1,Hm=LO,Hx=HI_,H0=22.25,HH=H):
    a=(q-1)/5; y=np.log10(np.maximum(Y,1e-9)); L=np.interp(Hz,HH,y); L=np.where(Hz<HH[0],y[0]+(y[1]-y[0])/(HH[1]-HH[0])*(Hz-HH[0]),L); k=(Hz>=Hm)&(Hz<Hx); return float(np.sum((n*a*np.log(10)*10**(a*(Hz-H0))*10**L*.01)[k]))
def P(x,k,e=err): return float(np.mean(poisson.cdf(k,x*np.exp(np.log(e)*norm.ppf(u)))))
lim=lambda x,k=0,e=err:.1*brentq(lambda t:P(x*t,k,e)-.05,1e-4,500); g=np.linspace(2.5,4.5,201)
def cross(f):
    p=np.array([f(q) for q in g]); return [round(float(np.interp(.05,p[i:i+2],g[i:i+2])),2) for i in range(200) if p[i]<.05<=p[i+1]][:1]
out={}
def show(nm,Y,HH=H,e=err):
    x=[fold(Y,q,HH=HH) for q in QQ]; r=dict(expected=x,none=[P(v,0,e) for v in x],two=[P(v,2,e) for v in x],limit=[lim(v,0,e) for v in x],rubin=[lim(v,0,e)*D[q] for q,v in zip(QQ,x)],slope=cross(lambda q:P(fold(Y,q,HH=HH),0,e)),slope2=cross(lambda q:P(fold(Y,q,HH=HH),2,e))); out[nm]=r
    print('%-44s'%nm,'expected',np.round(x,2),'none',['%.2g'%v for v in r['none']],'two',['%.2g'%v for v in r['two']],'Rubin',np.round(r['rubin'],1),'slope none, two',r['slope'],r['slope2'])
show('main',R); show('main, error 1.23 only',R,e=1.23); f=d['main']['engel'][0]/96; print('main / Engelhardt: %.2f'%f); show('main lowered to Engelhardt',R/f); show('stars of type M (reach x 0.85)',R*.85); show('young stars (reach x 1.2)',R*1.2)
for k,nm in (('amendment3','lower variant (Amendment 3)'),('amendment2','linear scaling (Amendment 2)'),('frozen','as first frozen')): show(nm,np.array(d[k]['R']),e=d[k]['err'])
c=np.load(B2+'/data/composite.npz'); show('second program before the repair',c['C'],HH=c['Hs'])
# two unfavourable changes together, and routes that do without the multiplier (Amendment 5)
A3=np.array(d['amendment3']['R']); S=W+'/../separate_check/data/'; rr=json.load(open(S+'reach_recur.json')); r7=json.load(open(S+'reach_123.json')); LS=np.array(rr['reach']['f from fast asteroids']); LA=np.array(rr['reach']['f from all asteroids']); P7=np.array(r7['constants 0.7 only']); assert list(rr['HI'])==list(H)
EIGHT=[k for k in out if k!='main, error 1.23 only']; assert len(EIGHT)==8
show('two: Engelhardt and stars of type M',R/f*.85); show('two: Amendment 3 and stars of type M',A3*.85); show('two: Amendment 3 and a third lost',A3*2/3); show('two: Engelhardt and Amendment 3',A3/f)
show('pointings alone, constant 0.7',P7); show('last-seen dates, fast finds',LS); show('last-seen dates, all finds',LA)
PRE=3.65; POST=8.92; r1=[]
for q in QQ: x=fold(R,q); r1.append([lim(x),lim(x*(POST+PRE)/POST,1),lim(x,2)])
out['limits_none_with1I_any']=r1; print('density limit: none since 1I | 1I and the years before counted | all finds since 1I:',np.round(r1,3).tolist())
out['share_above_2km']=[1-fold(R,q,Hm=17.)/fold(R,q) for q in QQ]; out['share_above_08km']=[1-fold(R,q,Hm=19.)/fold(R,q) for q in QQ]; out['share_H12']=[1-fold(R,q,Hm=12.)/fold(R,q) for q in QQ]; print('share of the expected finds from objects above about 2 km',np.round(out['share_above_2km'],2),'above 0.8 km',np.round(out['share_above_08km'],2),'brighter than H 12',np.round(out['share_H12'],2))
for k in ('main','frozen'): print(k,'alone since 1I at 0.1: ATLAS',[round(r['atlas_alone'],2) for r in d[k]['rows']],'Catalina',[round(r['catalina_alone'],2) for r in d[k]['rows']])
out['density_one_size']=dict(I1=d['main']['I1'],none02=d['main']['none02'],none01=d['main']['none01'],today=1/(d['main']['I1']*(POST+PRE)/POST)); print('1I size: density today %.3f'%out['density_one_size']['today'])
full=EIGHT; print('Rubin limit over the eight versions',[('%.1f-%.1f'%(min(out[k]['rubin'][i] for k in full),max(out[k]['rubin'][i] for k in full))) for i in range(5)],'| none at q 3:',['%.2g'%out[k]['none'][2] for k in full],'at 3.5',['%.2g'%out[k]['none'][3] for k in full]); TWO=[k for k in out if k.startswith('two:')]
b={float(m.group(1)):float(m.group(2))*10/3 for m in (re.match(r'base H ([\d.]+) inert det: .*three nights ([\d.e+]+), four nights',l) for l in open(B2+'/../logs/rubin_base.txt')) if m}; need=10*lim(1.); hs=[h for h in sorted(b) if 12<=h<=24]; nolaw={nm:{h:need*b[h]/float(np.exp(np.interp(h,H,np.log(Y)))) for h in hs} for nm,Y in (('main',R),('last seen',LS),('lowered',R/f))}; out['no_law']=dict(need=need,**nolaw)
print('Rubin in ten years without a size law: 95 per cent limit on the old finds %.2f;'%need,{nm:'%.1f to %.1f'%(min(x.values()),max(x.values())) for nm,x in nolaw.items()},'sizes H',hs)
out['groups']=dict(eight=EIGHT,two=TWO); print('groups: none at q 2.8 / 3 | eight %.3f / %.3f to %.3f | two changes %.3f / %.3f to %.3f; slope limits eight %.2f to %.2f, two %.2f to %.2f; Rubin eight %.1f to %.1f, two %.1f to %.1f'%(max(out[k]['none'][1] for k in EIGHT),min(out[k]['none'][2] for k in EIGHT),max(out[k]['none'][2] for k in EIGHT),max(out[k]['none'][1] for k in TWO),min(out[k]['none'][2] for k in TWO),max(out[k]['none'][2] for k in TWO),*[fn(out[k]['slope'][0] for k in g_) for g_ in (EIGHT,TWO) for fn in (min,max)],*[fn(x for k in g_ for x in out[k]['rubin']) for g_ in (EIGHT,TWO) for fn in (min,max)]))
for nm,Y in (('main',R),('last seen, fast',LS)): print(nm,'q 3, large ones active above 2 km, 0.8 km:',[(round(fold(Y,3.,Hm=h),2),round(P(fold(Y,3.,Hm=h),0),3)) for h in (17.,19.)])
json.dump(out,open(W+'/data/after.json','w')); print('RESULT after done')
