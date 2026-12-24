"""Every numeral in the paper is either a macro made from the output files (recomputed and compared here) or stands in the list below with its source.
usage: python3 check_numbers.py paper.tex"""
import re,sys,json,os,hashlib,gzip,numpy as np
H=os.path.dirname(os.path.abspath(__file__));O=os.path.join(H,'..','out','');J=lambda f:json.load(open(O+f));tex=open(sys.argv[1]).read();bad=0
R,S,N,T2=J('result.json'),J('second.json'),J('numbers.json'),J('second_template.json')
def fail(*a):
    global bad;bad+=1;print('FAIL',*a)
# 1. macros: used ones exist, and the headline ones agree with result.json by an independent formatting
used=set(re.findall(r'\\nn\{([^}]*)\}',tex))
for k in used:
    if k not in N: fail('macro without value',k)
def num(s): return [float(x) for x in re.findall(r'[-+]?\d+\.?\d*',s.replace('\\,','').replace('\\pm',' '))]
P=dict(M='main',O='old',T='oldT_newcal',V='draws',J='jack',C='control',K='close',L='controls_joined',Z='no_neighbour_cut',B='removed',H='share');n=0
for p,q in list(P.items())+[('S',None)]:
    o=R[q] if q else S
    for b,l in (('N','nopole'),('P','pole')):
        for c,d in (('s','speed'),('d','direction'),('b','both')):
            v=o[f'{l}_{d}'];x=num(N[p+b+c]);ok=abs(x[0]-v[0])<=.0051 and abs(x[1]-v[1])<=.0051 and abs(float(N[p+b+c+'Q'])-abs(v[3]))<=.051 and abs(float(N[p+b+c+'N'])-abs(v[2]))<=.051
            if q and not (abs((1-v[0])/v[1]-v[3])<1e-6 and abs(v[0]/v[1]-v[2])<1e-6): ok=False
            n+=1
            if not ok: fail(p+b+c,N[p+b+c],v)
V1,SV=J('result_v1.json'),J('second_v1.json')
for p,o in (('Y',V1['main']),('U',SV)):
    for b,l in (('N','nopole'),('P','pole')):
        for c,d in (('s','speed'),('d','direction'),('b','both')): v=o[f'{l}_{d}'];x=num(N[p+b+c]);n+=1;(abs(x[0]-v[0])<=.0051 and abs(x[1]-v[1])<=.0051 and abs(float(N[p+b+c+'Q'])-abs(v[3]))<=.051) or fail(p+b+c,N[p+b+c],v)
for l in V1['main']: n+=1;abs(V1['main'][l][0]-R['v1'][l][0])<.02 or fail('version 1 made again from the table',l,V1['main'][l],R['v1'][l])
# combined values recomputed from the channels
for q in P.values():
    for l in ('nopole','pole'): a,b=R[q][l+'_speed'],R[q][l+'_direction'];w=np.array([a[1]**-2,b[1]**-2]);x=(w@[a[0],b[0]])/w.sum();e=w.sum()**-.5;n+=1;(abs(x-R[q][l+'_both'][0])<1e-9 and abs(e-R[q][l+'_both'][1])<1e-9) or fail('combination',q,l)
# 2. the released table and hashes
with gzip.open(os.path.join(H,'..','data','pairs.csv.gz'),'rt') as h: next(h);rows=[r.rstrip().split(',') for r in h]
ok_=lambda r:r[17]=='1' and r[21]=='0';fz={c:sum(r[0]==c and ok_(r) for r in rows) for c in '012'};v1n=sum(r[0]=='0' and r[17]=='1' for r in rows);al={c:sum(r[0]==c for r in rows) for c in '012'}
for c,q in (('0','N'),('1','NC'),('2','NK')):
    if fz[c]!=num(N[q])[0]: fail('pairs',c,fz[c],N[q])
if v1n!=num(N['NY'])[0] or v1n-fz['0']!=num(N['NB'])[0]: fail('version 1 pairs',v1n,N['NY'],N['NB'])
s,u,D,M=[np.array([float(r[i]) for r in rows if r[0]=='0' and ok_(r)]) for i in (6,8,5,7)]
for a,b,t in ((np.median(s),num(N['medS'])[0],1),(np.median(D),num(N['medD'])[0],1),((u>1.4).sum(),num(N['nT'])[0],.5),((u>3).sum(),num(N['nTh'])[0],.5),(np.percentile(s,16),num(N['loS'])[0],60),(np.percentile(s,84),num(N['hiS'])[0],60)):
    if abs(a-b)>t: fail('sample',a,b)
for f,h0 in (('rule_frozen.md','314a65b8'),('sealed_result.json','1381aba4')):
    g=[p for p in (os.path.join(H,'..',f),) if os.path.exists(p)]
    if not g or not hashlib.sha256(open(g[0],'rb').read()).hexdigest().startswith(h0) or h0 not in tex: fail('hash',f)
se=json.load(open(os.path.join(H,'..','sealed_result.json')))
for a,b in ((se['speed']/.657,R['old']['pole_speed'][0]),(se['direction']/.730,R['old']['pole_direction'][0])):
    if abs(a-b)>.002: fail('sealed against refit',a,b)
# 3. numerals written by hand
LIT=json.load(open(os.path.join(H,'literals.json')));body=tex[tex.index('\\begin{abstract}'):tex.index('\\section*{Acknow')]
body=re.sub(r'\\begin\{figure\}\[t\]\\centering\\includegraphics\[[^\]]*\]\{[^}]*\}','',body)
for pat in (r'\\nn\{[^}]*\}',r'\\cite[tp]?\*?(\[[^\]]*\])*\{[^}]*\}',r'\\citealt\{[^}]*\}',r'\\(ref|label|rawinput|setlength|begin|end|texttt)\{[^}]*\}(\{[^}]*\})?',r'\\multicolumn\{\d\}\{c\}',r'\\parbox\{[^}]*\}',r'\\cline\{[^}]*\}'): body=re.sub(pat,' ',body)
num_=sorted(set(re.findall(r'\d[\d\\,]*\.?\d*(?:\\times10\^\{-?\d+\})?',body)));m=0
for x in num_:
    y=x.rstrip('\\,.');m+=1
    if y not in LIT: fail('numeral without source:',x,'...',body[max(0,body.index(x)-45):body.index(x)+25].replace('\n',' '))
ev=dict(R=R,S=S,T2=T2,np=np,al=al,M=M,s=s,u=u,json=json,N=N,num=num,O=O)
for k,v in LIT.items():
    if v.startswith('='):
        t,f=v[1:].split('|')
        try: a=eval(f,ev)
        except Exception as e: fail(k,repr(e));continue
        if abs(a-num(k.replace('\\times10^{','e').replace('}',''))[0] if 'times' not in k else 0)>float(t): fail('literal',k,'file gives',a)
print('macros in the text',len(used),'; values compared',n,'; numerals by hand',m,'; failures',bad);print('RESULT','ALL AGREE' if not bad else 'NOT CLEAN');sys.exit(bool(bad))
