"""Second, independent estimate of the wall (written without the fit code): own formula code, own reading of the archive table, a step function against the random pairing, no curve assumed above the wall.
 For every trial wall w: expected number of real systems within 0.10 dex above and below w from the random pairing (scaled to the systems 0.1 to 0.5 above) against the seen number; the wall = w with the largest Poisson likelihood ratio for 'nothing below but a share f'."""
import csv,math,random
D=__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..','data',''); random.seed(17)
ok={r['source_id'] for r in csv.DictReader(open(D+'val.csv')) if r['strict_sample']=='true'}; S=[]
for fn in ('mo.csv','mo_supp.csv'):
    for r in csv.DictReader(open(D+fn)):
        if r['solution_type']!='OrbitalAlternativeMultiple' or r['source_id'] not in ok: continue
        o=sorted([(float(r['period'+k]),float(r['period'+k+'_error']),float(r['eccentricity'+k]),float(r['eccentricity'+k+'_error']),float(r['semi_major_axis'+k])/float(r['semi_major_axis'+k+'_error'])) for k in('','2')])
        i,u=o
        if min(i[4],u[4])<8 or i[1]/i[0]>.05 or u[1]/u[0]>.05 or u[3]>.15 or u[0]>=3300: continue
        q=u[0]/i[0]
        if any(abs(q-k)<.01*k for k in(2,3,4,5)) or any(abs(u[0]-c)<.02*c for c in(31.485,62.97,125.94,188.91,182.6,365.25)): continue
        S.append((i[0],u[0],u[2]))
def L(e,q=.4): a=2.8*((1+q)*(1+e)/math.sqrt(1-e))**.4/(1-e); return math.sqrt(a**3/(1+q))
x=sorted(math.log10(p2/p1/L(e)) for p1,p2,e in S); n=len(S); Z=[]
for _ in range(60):
    T=[(b,c) for a,b,c in S]; random.shuffle(T)
    for (a,_,_),(b,c) in zip(S,T):
        if b/a>1.3 and abs(1/a-1/b)>.0015: Z.append(math.log10(b/a/L(c)))
cnt=lambda v,a,b:sum(a<=t<b for t in v)
def wall(x,Z,m):
    best=None
    for k in range(-30,31):
        w=k*.01; sc=cnt(x,w,w+.35)/max(cnt(Z,w,w+.35),1); lo=cnt(x,w-.5,w); el=cnt(Z,w-.5,w)*sc; hi=cnt(x,w,w+.1); eh=cnt(Z,w,w+.1)*sc
        f=lambda n,m:n*math.log(m)-m if m>0 else (0 if n==0 else -1e9)
        g=f(lo,max(lo,.5))-f(lo,max(el,.5))
        if lo<el and (best is None or g>best[0]): best=(g,w,lo,el,hi,eh)
    return best
b=wall(x,Z,60); print('n',n,'wall at %.2f, likelihood gain %.1f; below: seen %d expected %.1f; first 0.1 dex above: seen %d expected %.1f'%(b[1],b[0],*b[2:])); B=[]
for _ in range(200): y=[random.choice(x) for _ in x]; q=wall(y,Z,60); B.append(q[1]) if q else None
B.sort(); print('bootstrap 16-84%%: %.2f %.2f'%(B[int(.16*len(B))],B[int(.84*len(B))])); print('ten smallest x',[round(t,3) for t in x[:10]])
