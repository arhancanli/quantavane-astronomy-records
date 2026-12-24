"""Compares the note with the files. Plain Python, no other package needed. usage: python check_paper.py
1. six limits are computed again from the 4000 artificial catalogues in data/catalogues.csv, and the limits of the heavy mergers from heavy/data/heavy_catalogues.csv
2. data/limits.csv must agree with data/result.json at every distance
3. tex/numbers.tex and tex/tab_lim.tex are made again and must be identical; every number macro of the text must exist and be used
4. the checksums of the rules must hold
5. every number typed by hand in the text (equations left out) must stand in data/typed_numbers.csv, as often as it occurs; where a file is given its words must be found there"""
import os,re,csv,json,sys,math,hashlib,collections,bisect
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import make_numbers as M
csv.field_size_limit(10**8); P=M.P; rd=M.rd; bad=[]; r=json.loads(rd('data/result.json'))
def cls(rows,plain=False):
    S=[(float(x[1]),float(x[2]),sorted(map(float,x[3:]))) for x in rows]; t=S[0][1]; c=[bisect.bisect_right(s,t+5e-4)/len(s) for _,_,s in S]; v=[1. if not plain else max(c[0],1e-9)]+[(x if plain else x/max(c[0],1e-9)) for x in c[1:]]
    for i in range(1,len(v)): v[i]=min(v[i],v[i-1])
    i=next(i for i,x in enumerate(v) if x<=.1); a,b=math.log(max(v[i-1],1e-4)),math.log(max(v[i],1e-4)); return S[i-1][0]+(S[i][0]-S[i-1][0])*(a-math.log(.1))/(a-b)
C=collections.defaultdict(list); n=0
for x in csv.reader(open(P+'data/catalogues.csv')):
    if x[0]!='case': C[x[0]].append(x)
for k,(f,i) in {a+'_'+b:(s,j) for a,j in (('planck',26),('time_free_15',97),('distance_free',98)) for b,s in (('plus','int+'),('minus','int-'))}.items():
    u=cls(C[k]); w=r[f]['limit'][i]; n+=1; abs(u-w)<=.003 or bad.append(f'{k}: again {u:.4f}, result.json {w:.4f}')
def cls5(rows,q): # the same recipe at 95 per cent, for the heavy mergers
    S=[(float(x[1]),float(x[2]),sorted(map(float,x[3:]))) for x in rows]; c=[bisect.bisect_right(s,S[0][1]+5e-4)/len(s) for _,_,s in S]; v=[1.]+[x/max(c[0],1e-9) for x in c[1:]]
    for i in range(1,len(v)): v[i]=min(v[i],v[i-1])
    i=next(i for i,x in enumerate(v) if x<=q); a,b=math.log(max(v[i-1],2e-4)),math.log(max(v[i],2e-4)); return S[i-1][0]+(S[i][0]-S[i-1][0])*(a-math.log(q))/(a-b)
hv=[x for x in csv.reader(open(P+'heavy/data/heavy_catalogues.csv')) if x[0]=='heavy']; hr=json.loads(rd('heavy/data/result_claim.json'))['all later heavy mergers']
for q,k in ((.1,'limit90'),(.05,'limit95')): n+=1; abs(cls5(hv,q)-hr[k])<=.004 or bad.append(f'heavy mergers {k}: again {cls5(hv,q):.4f}, result {hr[k]:.4f}')
len(list(csv.DictReader(open(P+'heavy/data/heavy_mergers.csv'))))==hr['events']+1 or bad.append('heavy_mergers.csv has another length')
L=list(csv.DictReader(open(P+'data/limits.csv'))); len(L)==len(r['depths']) or bad.append('limits.csv has another length')
for i,l in enumerate(L):
    for a,f in (('inside_plus','int+'),('inside_minus','int-'),('outside_plus','ext+'),('flat','R')):
        for b,g in (('limit90','limit'),('noise50','exp'),('chance','chance')): n+=1; abs(float(l[a+'_'+b])-r[f][g][i])<1e-4 or bad.append(f'limits.csv {a}_{b} row {i}')
rd('tex/numbers.tex')==M.tex() or bad.append('numbers.tex differs'); rd('tex/tab_lim.tex')==M.tab() or bad.append('tab_lim.tex differs')
for c in ('rule/checksums.txt',):
    for x in rd(c).split('\n'):
        y=x.split()
        if len(y)==2: hashlib.sha256(open(P+'rule/'+y[1],'rb').read()).hexdigest()==y[0] or bad.append('checksum of '+y[1])
t=rd('tex/paper.tex'); b=t[t.index(r'\begin{abstract}'):t.index(r'\section*{Acknowledgements}')]; have=set(M.macros())|{'ScanWord','Loose'}; used=set(re.findall(r'\\n([A-Z][A-Za-z]*)(?![A-Za-z])',t+rd('tex/words.txt')))-{'abla'}; bad+=['macro missing: '+u for u in used-have]
b=re.sub(r'(?s)\\begin\{equation\}.*?\\end\{equation\}',' ',b); b=re.sub(r'\\(cite[pt]?\*?|includegraphics|label|ref|rawinput|vspace|href|bibitem)(\[[^\]]*\])*\{[^}]*\}',' ',b); b=re.sub(r'\\n[A-Z][A-Za-z]*',' ',b+rd('tex/words.txt')); lit=collections.Counter(re.findall(r'(?<![A-Za-z\d.])\d+(?:\.\d+)?',b)); K=collections.Counter()
for x in csv.DictReader(open(P+'data/typed_numbers.csv')):
    K[x['number']]+=int(x['times'])
    if x['file']: re.sub(r'\s+',' ',x['words']) in re.sub(r'\s+',' ',rd(x['file'])) or bad.append(f"{x['number']}: not found in {x['file']}: {x['words']}")
bad+=[f'typed number {k}: {lit[k]} times in the text, {K[k]} in typed_numbers.csv' for k in sorted(set(lit)|set(K)) if lit[k]!=K[k]]
print(f'{n} values compared, {len(used)} computed numbers and {sum(lit.values())} typed numbers ({len(lit)} different) in the text'); print('ALL AGREE' if not bad else 'PROBLEMS:\n'+'\n'.join(bad)); sys.exit(bool(bad))
