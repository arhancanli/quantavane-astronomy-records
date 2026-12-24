# check_numbers.py: works out every result quoted in the paper from logs/ and data/ and looks for it in paper/paper.tex, with the words around it
#   python check_numbers.py
import os,re,csv,sys
import numpy as np
from share_common import ROOT,LOGS,DATA,rows
from correction import fitted,load,ladder
def pm(v,lo,hi):
    v,lo,hi=float(v),float(lo),float(hi); a,b='%.2f'%(hi-v),'%.2f'%(v-lo); return '$%.2f\\pm%s$'%(v,a) if a==b else '$%.2f^{+%s}_{-%s}$'%(v,a,b)
def values():
    V={}; T=list(csv.DictReader(open(os.path.join(DATA,'bursts.csv')))); R=[r for r in T if r['used']=='1']; z=np.array([float(r['redshift']) for r in R]); log=lambda f:open(os.path.join(LOGS,f)).read()
    V.update(nlist=len(T),n68=len(R),n60=sum(r['strict']=='1' for r in T),zmin='%.2f'%z.min(),zmax='%.2f'%z.max(),zmed='%.2f'%np.median(z)); assert sum(r['public_before_2025_fit_was_posted']=='1' for r in R)==13
    for k,t in (('nchime','CHIME'),('naskap','ASKAP'),('ndsa','DSA'),('nmeer','MeerKAT')): V[k]=sum(r['telescope']==t for r in R)
    assert V['nchime']+V['naskap']+V['ndsa']+V['nmeer']==V['n68']
    for k,key in dict(main='main',strict='strict',ne25='main_ne2025',far='far',near='near',nomeer='nomeerkat',chime='chime',askap='askap',dsa='dsa',simfree='simfree',F3='F3',F1='F1',growth3='growth3',old='old',h73='h73').items(): f=fitted(key); V[k]=pm(*f[:3])
    V['lg3']='%.2f'%fitted('growth3')[3]; V['pg3']='%.0f'%(100*fitted('growth3')[5]); f=fitted('main'); V['p1']='%.0f'%(100*f[7]); V['mshort']='%.2f'%f[0]
    c=log('correction.log'); g=lambda p,s=c:re.search(p,s)
    for k,lab,a,b in (('c','68 bursts','llfit','llsmp'),('cs','strict 60','stfit','stsmp')):
        m=g(r'RESULT %s corrected \| ([\d.]+) \(([\d.]+) to ([\d.]+) from the width of the fit; ([\d.]+) to ([\d.]+) from[^|]*\| lower limit 95 percent: ([\d.]+) from the fit, ([\d.]+)'%lab); v,lo,hi=map(float,m.groups()[:3]); e='%.2f'%((hi-lo)/2)
        V['c68' if k=='c' else 'cst']='%.2f'%v; V['c68e' if k=='c' else 'cste']=e; V[a]='%.2f'%float(m[6]); V[b]='%.2f'%float(m[7])
    main=c.split('RESULT strict 60')[0]; word=lambda n:'none' if n=='0' else {'1':'one','2':'two','3':'three','4':'four','5':'five'}.get(n,n)
    for t in ('70','80','90'): m=re.search(r'true 0.%s: (\d+) of (\d+) samples.*?highest ([\d.]+)'%t,main); assert m[2]=='200'; V['n'+t]=word(m[1]); V['h'+t]=m[3]
    V['sn70']=word(re.search(r'true 0.70: (\d+) of 200',c.split('RESULT strict 60 corrected')[1])[1]); V['n100']=word(re.search(r'true 1.00: (\d+) of 200',main)[1]); L=dict(re.findall(r'(\d\.\d\d)>([\d.]+)',main.split('\n')[0]))
    for a,b in (('l70','0.70'),('l80','0.80'),('l90','0.90'),('l100','1.00')): V[a]='%.2f'%float(L[b])
    V['shift']='%.2f'%np.mean([float(L[k])-float(k) for k in ('0.70','0.80','0.90','1.00')]); V['sc']='%.2f'%float(re.search(r'scatter ([\d.]+)',main)[1])
    S=re.findall(r'SCENARIO (\S+) \| ([^|]+) \| true 0.90 fitted ([\d.]+) \+- [\d.]+, scatter ([\d.]+) \| the 68 bursts corrected with it: ([\d.]+), 5 percent mark ([\d.]+)',c); assert len(S)==11
    V['s_none']='%.2f'%float([s for s in S if s[0]=='none_90'][0][2]); q=[float(s[4]) for s in S]; V['smin'],V['smax']='%.2f'%min(q),'%.2f'%max(q)
    V['rows']='\n'.join('%s & %.2f & %.2f & %.2f & %.2f\\\\'%(l.strip(),float(a),float(b),float(d),float(e)) for _,l,a,b,d,e in S); q=[float(s[5]) for s in S]; V['lmin'],V['lmax']='%.2f'%min(q),'%.2f'%max(q); V['s_growth']='%.2f'%float([s for s in S if s[0]=='growth_90'][0][2]); V['s_tel']='%.2f'%float([s for s in S if s[0]=='telescope_90'][0][2])
    for k in ('70','80'): m=re.search(r'TEST full_%s_smooth \|.*?highest ([\d.]+), (\d+) of 200 samples'%k,c); V['ns'+k]=word(m[2]); V['hs'+k]=m[1]
    m=re.search(r'TEST none_70 \|.*?highest ([\d.]+), (\d+) of 200',c); V['nn70']=word(m[2])
    o=log('first_fit.log')
    for k,m,t in (('free68','free','the 68'),('pr68','printed','the 68'),('di68','direct','the 68'),('dist','direct','strict 60')): V[k]=pm(*re.search(r'RESULT %s \| %s[^|]*\| n \d+ \| share ([\d.]+) \(([\d.]+) to ([\d.]+)\)'%(m,t),o).groups())
    m=re.search(r'RESULT places \| the 68 \| n 68 \| below 0.05: (\d+), above 0.95: (\d+)',o); V['nout']=int(m[1])+int(m[2]); m=re.search(r'the 68 \|.*?expected ([\d.]+) \| averaged chance ([\d.]+)',log('printed_errors.log')); V['nexp']='%.0f'%float(m[1]); V['pfold']='%.2f'%float(m[2])
    V['ploc60']='%.3f'%float(re.search(r'RESULT places \| strict 60 \|.*?location p ([\d.]+)',o)[1]); m=re.search(r'strict 60 \|.*?averaged chance ([\d.]+) \| averaged location p ([\d.]+)',log('printed_errors.log')); V['pfold60']='%.2f'%float(m[1]); V['plf60']='%.2f'%float(m[2])
    return {k:str(v) for k,v in V.items()}
norm=lambda s:re.sub(r'\s+',' ',s)
if __name__=='__main__':
    V=values(); tex=norm(open(os.path.join(ROOT,'paper','paper.tex')).read()); P=[l.rstrip('\n').split('\t') for l in open(os.path.join(DATA,'number_pieces.txt'))]; bad=0
    for a,k,b in P:
        if norm(a+V[k].replace('\n',' ')+b) not in tex: bad+=1; print('NOT FOUND:',k,V[k],'in "...%s<>%s..."'%(a,b))
    print('RESULT %d places with results checked, %d not found'%(len(P),bad)); sys.exit(bad>0)
