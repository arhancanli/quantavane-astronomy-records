"""Compares every number of the paper with the files.
1. data/results.json is computed again from the likelihoods (joint.py) and must agree; the checksums of the rule must hold
2. tex/numbers.tex and the tables are made again and must be identical; every macro used in the text must exist
3. every number typed by hand in the text must be listed in data/typed_numbers.csv as often as it occurs, and each test given there must be true
usage: python check_paper.py"""
import re,csv,json,sys,collections,hashlib,numpy as np
import joint as Q, make_numbers as M
R=M.R; T=open(R+'tex/paper.tex').read(); bad=[]; old=json.load(open(R+'data/results.json')); new=dict(first=Q.first(),second=Q.second(),more=Q.more()); cnt=[0]
def same(a,b,w):
    if isinstance(a,dict): [same(a[k],b[k],w+'/'+str(k)) for k in a]
    elif isinstance(a,list): [same(x,y,w) for x,y in zip(a,b)]
    else: cnt[0]+=1; abs(a-b)<=1e-6*max(1,abs(a)) or bad.append(f'joint.py gives {b}, results.json {a}: {w}')
same(old,new,'')
for l in open(R+'rule/checksums.txt'):
    p=l.split()
    if len(p)==2 and len(p[0])==64 and hashlib.sha256(open(R+'rule/'+p[1],'rb').read()).hexdigest()!=p[0]: bad.append('checksum of '+p[1])
for n,s in (('numbers.tex',M.tex()),('tab_events.tex',M.tab_events()),('tab_cal.tex',M.tab_cal()),('tab_gw.tex',M.tab_gw())):
    if open(R+'tex/'+n).read()!=s: bad.append(n+' differs')
b=T[T.index(r'\begin{document}'):T.index(r'\section*{Acknowledgements}')]; used=set(re.findall(r'\\n([A-Z][A-Za-z]*)\{\}',b)); have=M.macros(); bad+=['macro not defined: '+u for u in used-set(have)]
b=re.sub(r'\\(renewcommand|setlength)\{[^}]*\}\{[^}]*\}|p\{[^}]*\}|\\multicolumn\{\d\}|\\cmidrule\S*',' ',b); b=re.sub(r'\\(cite[pt]?\*?|includegraphics|label|ref|rawinput|vspace)(\[[^\]]*\])*\{[^}]*\}',' ',b); b=re.sub(r'\\n[A-Z][A-Za-z]*\{\}',' ',b); b=re.sub(r'GW\d{6}(\\_\d{6})?|GWTC-\d\.\d|SEOBNRv4',' ',b)
lit=collections.Counter(re.findall(r'(?<![A-Za-z\d.])\d+(?:[.:]\d+)?',b)); listed=collections.Counter(); done=0; rule={k:open(R+f'rule/{k}.md').read() for k in ('rule','amendment1','amendment2','amendment3','power')}; sums=open(R+'rule/checksums.txt').read(); logs={k:open(R+f'data/logs/{k}.log').read() for k in ('calibrate','pure_tones','shuffle_starts_gw250114','published_first_run')}
for r in csv.DictReader(open(R+'data/typed_numbers.csv')):
    listed[r['number']]+=int(r['times'])
    if r['test']:
        try: ok=bool(eval(r['test'],dict(M=M,A=M.A,B=M.B,K=M.K,W=M.W,H=have,np=np,rule=rule,sums=sums,logs=logs,R=R,csv=csv)))
        except Exception as e: ok=False; print(r['number'],repr(e)[:120])
        done+=1; ok or bad.append(f"test fails: {r['number']} ({r['where from']})")
bad+=[f'typed number {k}: {lit[k]} times in the text, {listed[k]} in typed_numbers.csv' for k in sorted(set(lit)|set(listed)) if lit[k]!=listed[k]]
print(f'{cnt[0]} joint values computed again, {len(used)} computed numbers used in the text, {sum(lit.values())} typed numbers ({len(lit)} different), {done} tests'); print('ALL AGREE' if not bad else 'PROBLEMS:\n'+'\n'.join(bad)); sys.exit(bool(bad))
