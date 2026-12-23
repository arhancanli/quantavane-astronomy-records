import sys,re; sys.path.insert(0,sys.argv[1]); from ck2_lib import *
rng=np.random.default_rng(1); O={}
for l in open(D+'msc/orb.tsv',errors='ignore'):
    c=l.rstrip('\n').split('|')
    if len(c)<15: continue
    P=f(c[2])*(365.25 if c[13].strip()=='y' else 1); e=f(c[4]); O.setdefault(c[0].strip(),[]).append((c[1].strip().replace('.',','),P,e,c[14].strip() if len(c)>14 else '',f(c[8]),f(c[6])))
def up(s):
    a=[x.strip() for x in s.split(',')]
    if len(a)!=2: return None
    x,y=a
    return x[:-1] if len(x)>1 and x[:-1]==y[:-1] else x+y
S=[]
for w,L in O.items():
    for i in L:
        u=up(i[0])
        for o in L:
            if o is i or not np.isfinite(i[1]*o[1]*o[2]) or i[1]<=0: continue
            if u in [x.strip() for x in o[0].split(',')] and o[1]>i[1]: S.append((w,i[0],o[0],i[1],i[2] if np.isfinite(i[2]) else 0,o[1],o[2],i[3],o[3]))
seen=set(); S=[s for s in S if not((s[0],s[1],s[2]) in seen or seen.add((s[0],s[1],s[2])))]
Pi,ei,Po,eo=[np.array([s[k] for s in S],float) for k in(3,4,5,6)]; q=.5; eo=np.minimum(eo,.97)
def rep(lab,Pi,ei,Po,eo,names=None,k=None):
    k=np.ones(len(Pi),bool) if k is None else k; R=Po/Pi; x=np.log10(R/MA01(eo,ei,q)); xv=np.log10(R/V22(eo,np.minimum(ei,.9),q)); J=np.where(k&(R>1.5))[0]; j=rng.choice(J,(200,len(J))); xr=np.log10(Po[J][None]/Pi[j]/MA01(eo[J][None],ei[j],q)); ok=Po[J][None]/Pi[j]>1.5
    y=x[J]; print(lab,'n',len(J),'| MA01 bins seen (random): '+', '.join('%.2f..%.2f %d (%.1f)'%(a,b,((y>=a)&(y<b)).sum(),((xr>=a)&(xr<b)&ok).sum()/200) for a,b in((-9,-.1),(-.1,-.05),(-.05,0),(0,.05),(.05,.1),(.1,.2),(.2,.4))),'| V22<0:',(xv[J]<0).sum())
    if names is not None: 
        for t in J[np.argsort(y)][:14]: print('   ',names[t],'P %.3f %.2f R %.1f ein %.2f eout %.3f x %.3f v %.3f'%(Pi[t],Po[t],R[t],ei[t],eo[t],x[t],xv[t]))
gaia=np.array([bool(re.search('NSS|DR3|DR4|Gaia',s[7]+s[8])) for s in S]); nm=[(s[0],s[1],s[2],s[7][:16],s[8][:16]) for s in S]
rep('MSC June 2026, not from Gaia orbits',Pi,ei,Po,eo,nm,~gaia); rep('MSC, outer P<30 yr',Pi,ei,Po,eo,None,~gaia&(Po<11000)); rep('MSC visual, outer P>30 yr',Pi,ei,Po,eo,None,~gaia&(Po>11000))
B=[]
for t in('3','4','5'):
    h=None
    for l in open(D+'bork/b16_t%s.tsv'%t):
        c=l.rstrip('\n').split('\t')
        if c[0]=='recno': h=c; continue
        if h and c[0].strip().isdigit():
            r=dict(zip(h,c)); 
            if 'P2' in r and 'e2' in r and np.isfinite(f(r['P2'])*f(r['e2'])*f(r['P1'])): B.append((r['KIC'].strip(),f(r['P1']),f(r['P2']),f(r['e2']),f(r.get('e1','nan'))))
B=list({b[0]+str(b[2]):b for b in B}.values()); a=np.array([[b[1],b[2],b[3],b[4] if np.isfinite(b[4]) else 0] for b in B]); rep('Kepler eclipse timing (Borkovits 2016)',a[:,0],a[:,3],a[:,1],a[:,2],[b[0] for b in B])
