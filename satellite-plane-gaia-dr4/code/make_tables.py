"""the two tables of the paper, from the results. Writes tab_lists.tex and tab_poles.tex into the folder paper/"""
import os,sys;os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))));sys.path.insert(0,'code')   # run from anywhere: python code/make_tables.py
import csv,json,re
A=json.load(open('data/lists_program2.json'))['lists'][:7]; B=json.load(open('data/lists_program3.json')); X=open('logs/program3_extra.log').read(); W=open('logs/program3_new.log').read()
p3=[float(m) for m in re.findall(r'n=\d+ count [\d.]+ chance [\d.]+ p=([\d.]+) \|',X)][:7]; p3=[p3[0],p3[1],p3[2],p3[3],p3[4],p3[6]]
nw=re.search(r"\+ Virgo IV too\s+n=38 lnB \S+ f (\S+) \((\S+)-(\S+)\), width as classical <([\d.]+)",W); pn=re.search(r'^38: (\S+) against (\S+), p=([\d.]+)',W,re.M)
NM=['nobody','Kallivayalil+18, Patel+20 long-term (4)','Erkal+20, Patel+20 all; our rule (6)','\\textbf{Vasiliev 24 present, Cerny+26: main (7)}','Battaglia+22, with Tuc IV, Gru II (8)','Vasiliev 24 present and past, $P>0.2$ (13)','main sample, with three new galaxies']
pf=lambda p: '$<$0.001' if p<.001 else '%.3f'%p if p<.0095 else '%.2f'%p
L=[]
for i,r in enumerate(A):
    q=B[i] if i<6 else dict(f=float(nw[1]),lim=float(nw[4])); p=p3[i] if i<6 else float(pn[3]); a,b=sorted((r['p_sim'],p)); c,d=sorted((r['p_ceil'],r['p_floor'])); two=lambda x,y,f: f(x) if f(x)==f(y) else f(x)+', '+f(y)
    L.append('%s & %d & %.1f & %.1f & %s & %s & %.2f, %.2f & %.2f, %.2f\\\\'%(NM[i],r['n'],r['plus'],r['chance'],two(a,b,pf),two(c,d,pf),r['f'],q['f'],r['lim'],q['lim']))
os.makedirs('paper',exist_ok=True); open('paper/tab_lists.tex','w').write('\n'.join(L)+'\n'); print('\n'.join(L))
T=list(csv.DictReader(open('data/table_satellites.csv'))); g=lambda r: 'K' if r['group']=='classical' else 'N' if r['new_after_rule']=='1' else 'C' if r['main_sample']=='0' else ''
T.sort(key=lambda r:({'K':0,'':1,'C':2,'N':3}[g(r)],r['name'])); acc=lambda s: s.replace('ö','\\"o').replace('Bootes','Bo\\"otes')
mi=lambda x: ('$-$%.0f'%-x) if round(x)<0 else '%.0f'%abs(x)
c=lambda r: '%s & %s & %.0f & %s & %.0f & %.0f & %.2f & %.2f'%(acc(r['name']),g(r),float(r['l_pole']),mi(float(r['b_pole'])),float(r['spread_pole']),float(r['angle_to_normal']),float(r['in_plane']),float(r['by_chance']))
n=-(-len(T)//2); H='galaxy & & $l$ & $b$ & $\\sigma$ & $\\theta$ & $w$ & $w_0$'
o=['\\begin{tabular}{@{}llrrrrrr@{\\hspace{14pt}}llrrrrrr@{}}\\toprule',H+' & '+H+'\\\\\\midrule']+[c(T[i])+' & '+(c(T[i+n]) if i+n<len(T) else ' & & & & & & & ')+'\\\\' for i in range(n)]+['\\bottomrule\\end{tabular}']
open('paper/tab_poles.tex','w').write('\n'.join(o)+'\n'); print('RESULT tables',len(L),len(T))
