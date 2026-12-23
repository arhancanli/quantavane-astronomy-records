import json,glob,numpy as np,warnings,collections; warnings.filterwarnings('ignore')
from astropy.time import Time
from astropy.coordinates import get_body_barycentric_posvel
from astropy.utils import iers; iers.conf.auto_download=False
# --- when were they published: MPS batch numbers calibrated on much-observed bodies
B62='0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz'; dec=lambda s: 110000+sum(B62.index(c)*62**(3-n) for n,c in enumerate(s[1:]))
def obs(p):
    j=json.load(open(p)); t=(j[0] if isinstance(j,list) else j)['OBS80']; return [l for l in t.split('\n') if len(l)>=80 and l[14] not in 'sv']
cal=[]
for p in glob.glob('data/mpc/1364*.json')+glob.glob('data/mpc/1361*.json')+glob.glob('data/mpc/20*.json'):
    for l in obs(p):
        if l[72]=='~': cal.append((dec(l[72:77]),l[15:25].replace(' ','-')))
cal.sort(); N=np.array([c[0] for c in cal]); D=[c[1] for c in cal]; print('calibration points',len(cal))
def when(n):   # newest observation in any batch up to this one = earliest possible publication; nothing newer appears until later
    lo=max([d for m,d in cal if m<=n],default='-'); hi=[ (m,d) for m,d in cal if m>n][:1]; return lo
for o in ('2018_VM35','2016_SD106','2021_DK18','2021_RR205','2014_WB556','2013_RA109','2017_OF201','2023_KQ14'):
    r=collections.defaultdict(list)
    for l in obs('data/mpc/%s.json'%o): r[l[72:77]].append(l[15:25].replace(' ','-'))
    print(o,'; '.join('%s=MPS%s batch not before %s: obs %s..%s (%d)'%(k,dec(k) if k[0]=='~' else '',when(dec(k)) if k[0]=='~' else '?',min(v),max(v),len(v)) for k,v in sorted(r.items(),key=lambda z:min(z[1]))))
# --- barycentric elements by my own conversion, errors by the full covariance
mu=0.01720209895**2; MB=mu*1.00134198; ec=np.radians(84381.448/3600); R=np.array([[1,0,0],[0,np.cos(ec),np.sin(ec)],[0,-np.sin(ec),np.cos(ec)]])
def sun(jd): p,v=get_body_barycentric_posvel('sun',Time(jd,format='jd',scale='tdb'),ephemeris='builtin'); return R@p.xyz.to_value('au'),R@v.xyz.to_value('au/d')
def h2b(q,e,i,O,w,tp,jd):
    q,e,i,O,w,tp=[np.atleast_1d(np.asarray(x,float)) for x in (q,e,i,O,w,tp)]; i,O,w=np.radians([i,O,w]); a=q/(1-e); M=np.sqrt(mu/a**3)*(jd-tp); M=np.remainder(M+np.pi,2*np.pi)-np.pi
    E=np.sign(M)*np.minimum(np.cbrt(6*np.abs(M)),np.pi)
    for _ in range(80): E=E-np.clip((E-e*np.sin(E)-M)/(1-e*np.cos(E)),-.4,.4)
    r=a*(1-e*np.cos(E)); xv=a*(np.cos(E)-e); yv=a*np.sqrt(1-e*e)*np.sin(E); vx=-np.sqrt(mu*a)/r*np.sin(E); vy=np.sqrt(mu*a)/r*np.sqrt(1-e*e)*np.cos(E)
    P=np.array([np.cos(O)*np.cos(w)-np.sin(O)*np.sin(w)*np.cos(i),np.sin(O)*np.cos(w)+np.cos(O)*np.sin(w)*np.cos(i),np.sin(w)*np.sin(i)]); Q=np.array([-np.cos(O)*np.sin(w)-np.sin(O)*np.cos(w)*np.cos(i),-np.sin(O)*np.sin(w)+np.cos(O)*np.cos(w)*np.cos(i),np.cos(w)*np.sin(i)])
    s,sv=sun(jd); X=(xv*P+yv*Q).T+s; V=(vx*P+vy*Q).T+sv; r=np.linalg.norm(X,axis=1); a2=1/(2/r-(V**2).sum(1)/MB); h=np.cross(X,V); hn=np.linalg.norm(h,axis=1); ev=np.cross(V,h)/MB-X/r[:,None]; e2=np.linalg.norm(ev,axis=1)
    i2=np.arccos(h[:,2]/hn); O2=np.arctan2(h[:,0],-h[:,1]); node=np.stack([np.cos(O2),np.sin(O2),0*O2],1); m=np.cross(h/hn[:,None],node); w2=np.arctan2((ev*m).sum(1),(ev*node).sum(1)); return a2,a2*(1-e2),e2,np.degrees(i2),np.degrees(O2)%360,np.degrees(w2)%360,X
rng=np.random.default_rng(5); T21='2000 CR105,2003 VB12,2004 VN112,2010 GB174,2012 VP113,2013 FT28,2013 RA109,2013 SY99,2013 UT15,2014 SR349,2015 RX245'.split(',')
rows=[]
for p in glob.glob('data/obj/*.json'):
    d=json.load(open(p)); o=d['orbit']; E={x['name']:float(x['value']) for x in o['elements']}; des=d['object']['des']; full=d['object'].get('fullname','') ; import re; m=re.findall(r'\d{4} [A-Z]{2}\d*',full); nm=m[-1] if m else des
    if des=='90377': nm='2003 VB12'
    if des=='148209': nm='2000 CR105'
    jd=float(o['epoch']); a,q,e,i,O,w,X=h2b(E['q'],E['e'],E['i'],E['om'],E['w'],E['tp'],jd); a,q,e,i,O,w=[float(x[0]) for x in (a,q,e,i,O,w)]
    if not(140<a<1100 and q>40.5) and not (a>1000 and q>42): continue
    c=o.get('covariance'); prob=float('nan'); sp=''
    if c and c.get('data'):
        L=c['labels']; Cm=np.array(c['data'],float); el={x['name']:float(x['value']) for x in (c.get('elements') or o['elements'])}; key={'e':'e','q':'q','tp':'tp','node':'om','peri':'w','i':'i'}; mean=np.array([el[key[k]] if k in key else 0 for k in L]); S=rng.multivariate_normal(mean,Cm,4000,check_valid='ignore'); g=lambda k:S[:,L.index(k)]; ok=(g('e')<1)&(g('q')>1)
        A,QQ,EE,I,OO,W,_=h2b(g('q')[ok],g('e')[ok],g('i')[ok],g('node')[ok],g('peri')[ok],g('tp')[ok],float(c['epoch'])); prob=((A>150)&(A<1000)&(QQ>42)&(A>0)).sum()/4000; v=(OO+W-O-w+180)%360-180; sp='a %.0f..%.0f q %.2f..%.2f varpi %+.1f..%+.1f'%(*np.percentile(np.where(A>0,A,1e5),[2.5,97.5]),*np.percentile(QQ,[2.5,97.5]),*np.percentile(v,[2.5,97.5]))
    arc=float(o['data_arc'] or 0); rows.append((nm,a,q,i,(O+w)%360,O,arc,o['condition_code'],prob,sp,o['last_obs'],E['a']))
rows.sort(); 
for r in rows: print('%s %-11s a=%6.1f (helio %6.0f) q=%.2f i=%.1f varpi=%5.1f node=%5.1f arc=%d cc=%s Pcut=%.2f | %s'%('OLD' if r[0] in T21 else ('NEW' if 150<r[1]<1000 and r[2]>42 and r[6]>200 else ('one' if 150<r[1]<1000 and r[2]>42 else ' . ')),r[0],r[1],r[11],r[2],r[3],r[4],r[5],r[6],r[7],r[8],r[9]))
json.dump([[r[0],r[1],r[2],r[3],r[4],r[5],r[6],r[8]] for r in rows],open('data/members.json','w'))
