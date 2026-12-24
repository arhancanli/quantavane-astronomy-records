"""Compares the note with the files. usage: python check_paper.py
1. data/results.json is read again from the logs; the main odds are computed again from the stored values of every draw
2. tex/numbers.tex, tex/tab_spin.tex and data/results_by_model.csv are made again and must be identical; every number macro of the text must exist
3. the checksums of the rules must hold
4. every number typed by hand in the text must stand in data/typed_numbers.csv, as often as it occurs, and the words given there must be found in the named file"""
import os,re,csv,json,sys,math,hashlib,collections,numpy as np
import collect as C, make_numbers as M
P=C.P; bad=[]; R=C.results(); old=json.load(open(P+'data/results.json')); cnt=[0]; rd=lambda f:open(P+f).read()
def same(a,b,w):
    if isinstance(a,dict): (set(a)==set(b)) or bad.append('keys differ '+w); [same(a[k],b[k],w+'/'+str(k)) for k in a if k in b]
    elif isinstance(a,(list,tuple)): [same(x,y,w) for x,y in zip(a,b)]
    else: cnt[0]+=1; a==b or bad.append(f'{w}: logs {a}, results.json {b}')
same(R,old,'')
lme=lambda x:float(x.max()+np.log(np.exp(x-x.max()).mean())); near=lambda a,b,w,t=.006: abs(a-b)<=t or bad.append(f'{w}: {a:.3f} against {b}')
H=np.load(P+'data/heavy_ln.npz'); z=lambda k,o=None:lme(np.delete(H[k].astype(float),[] if o is None else [o],1).sum(1)); near(z('gap')-z('nogap'),R['choices']['main'][1],'zone over one power law'); near(z('gap')-z('pairing'),R['choices']['main'][2],'zone over smooth fit'); l=[z('gap',j)-z('pairing',j) for j in range(H['gap'].shape[1])]; near(min(l),R['loo'][2],'leave one out'); near(max(l),R['loo'][3],'leave one out')
F=np.load(P+'data/first_Z.npz'); near(lme(F['ZG'].astype(float).sum(0))-lme(F['ZN'].astype(float).sum(0)),R['A'],'first program'); e=np.load(P+'data/edge.npz'); q=np.interp([.5,.05,.95],np.cumsum(e['edge44'])-e['edge44']/2,e['E']); [near(a,b,'edge',.51) for a,b in zip(q,R['edge_second']['44'])]
T=list(csv.DictReader(open(P+'data/pairs.csv'))); len(T)==R['counts'][1] and sum(r['heavy']=='1' for r in T)==R['counts'][2] or bad.append('pairs.csv has other counts'); sum(float(r['chance_lighter_in_zone_if_no_zone'] or 0)>.5 for r in T)==R['count_zone'][0] or bad.append('count inside the zone')
rd('tex/numbers.tex')==M.tex() or bad.append('numbers.tex differs'); rd('tex/tab_spin.tex')==M.tab_spin() or bad.append('tab_spin.tex differs')
w='\n'.join(','.join('%.2f'%x if isinstance(x,float) else str(x) for x in r) for r in C.table(R)); [bad.append('results_by_model.csv differs') for a,b in zip(C.table(R),csv.reader(open(P+'data/results_by_model.csv'))) if [('%.2f'%x if isinstance(x,float) else str(x)) for x in a]!=b]
for r in rd('rule/checksums.txt').split('\n'):
    if len(r.split())==2 and hashlib.sha256(open(P+'rule/'+r.split()[1],'rb').read()).hexdigest()!=r.split()[0]: bad.append('checksum of '+r.split()[1])
t=rd('tex/paper.tex'); b=t[t.index(r'\begin{document}'):t.index(r'\section*{Acknowledgements}')]; used=set(re.findall(r'\\n([A-Z][A-Za-z]*|o[A-Z][A-Za-z]*)(?![A-Za-z])',b)); have=M.macros(); bad+=['macro not defined: '+u for u in used-set(have)]; bad+=['macro not used: '+u for u in set(have)-used]
b=re.sub(r'\\(cite[pt]?\*?|includegraphics|label|ref|rawinput|vspace)(\[[^\]]*\])*\{[^}]*\}',' ',b); b=re.sub(r'\\(begin|end)\{[^}]*\}(\[[^\]]*\])?(\{[lc]+\})?|\\multicolumn\{\d\}|\\texttt\{[^}]*\}|\\n[A-Zo][A-Za-z]*',' ',b); b=re.sub(r'GW\d{6}|GWTC-\d\.\d|SEOBNRv5PHM|NRSur7dq4|SHA-256',' ',b)
lit=collections.Counter(re.findall(r'(?<![A-Za-z\d.])\d+(?:\.\d+)?',b)); K=collections.Counter()
for r in csv.DictReader(open(P+'data/typed_numbers.csv')):
    K[r['number']]+=int(r['times'])
    if r['file']: re.sub(r'\s+',' ',r['words']) in re.sub(r'\s+',' ',rd(r['file'])) or bad.append(f"{r['number']}: not found in {r['file']}: {r['words']}")
bad+=[f'typed number {k}: {lit[k]} times in the text, {K[k]} in typed_numbers.csv' for k in sorted(set(lit)|set(K)) if lit[k]!=K[k]]
print(f'{cnt[0]} values read again from the logs, {len(used)} computed numbers and {sum(lit.values())} typed numbers ({len(lit)} different) in the text'); print('ALL AGREE' if not bad else 'PROBLEMS:\n'+'\n'.join(bad)); sys.exit(bool(bad))
