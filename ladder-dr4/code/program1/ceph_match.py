import csv,json,sys,uuid,urllib.request,re,io,glob
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from tapr import q
D=(__import__('os').path.abspath(__import__('os').environ.get('WORK','work'))+'/program1/')
pos=json.load(open(D+'ceph_gcvs.json')); V={}
for f in ('ceph_r21.csv','ceph_r22b.csv'):
    for r in csv.DictReader(open(D+f)): V.setdefault(r['name'],(float(r['V']),float(r['I']),float(r['logP'])))
out=[];N=list(pos)
for k in range(0,len(N),21):
    L=N[k:k+21]; w=' OR '.join("1=CONTAINS(POINT(ra,dec),CIRCLE(%s,%s,0.0012))"%(pos[n][0],pos[n][1].replace('+','')) for n in L)
    s=q("SELECT source_id,ra,dec,phot_g_mean_mag,bp_rp FROM gaiadr3.gaia_source WHERE phot_g_mean_mag<12.5 AND ("+w+")",500)
    if s.startswith('ERR'): print(s[:300]); sys.exit(1)
    T=list(csv.DictReader(io.StringIO(s)))
    for n in L:
        ra,de=float(pos[n][0]),float(pos[n][1]); v,i,lp=V[n]
        c=[(abs(float(t['phot_g_mean_mag'])-(v-0.0036*0-0.35*(v-i))),t) for t in T if abs(float(t['dec'])-de)<.0012 and abs(float(t['ra'])-ra)<.004]
        c.sort(key=lambda x:x[0])
        if not c or c[0][0]>0.8: print('CHECK',n,v,[(x[0],x[1]['phot_g_mean_mag']) for x in c])
        if pos[n][4] and abs(float(pos[n][4])-10**lp)>0.02*10**lp: print('period differs',n,pos[n][4],10**lp)
        if c: out.append((c[0][1]['source_id'],n,c[0][1]['phot_g_mean_mag'],c[0][1]['bp_rp']))
csv.writer(open(D+'ceph_ids.csv','w')).writerows([('dr3_id','name','G','bprp')]+out); print('matched',len(out),'of',len(N))
# clusters of Riess 2022b: members 13.5<G<17, Prob>=0.5
def rd(f):
    L=[l.rstrip('\n') for l in open(f,errors='ignore') if l.strip() and l[0]!='#']; h=[x.strip() for x in L[0].split('\t')]
    return [dict(zip(h,[x.strip() for x in l.split('\t')])) for l in L[3:]]
cl=rd(D+'hr_clusters.tsv'); nm=lambda s:re.sub(r'[^A-Za-z0-9]','',s).lower().replace('vandenbergh','vdbergh')
idx={nm(c['Name']):c for c in cl}; want={}
for r in csv.DictReader(open(D+'ceph_r22b.csv')):
    c=idx.get(nm(r['cluster']))
    print(r['name'],r['cluster'],'->',(c['Name'],c['ID'],c['N'],c['Plx']) if c else None)
    if c: want[c['ID']]=(r['name'],r['cluster'])
mem=[]
for f in sorted(glob.glob(D+'hr_mem_1*.tsv')):
    for m in rd(f):
        if m['ID'] in want and float(m['Prob'] or 0)>=.5: mem.append((m['GaiaDR3'],m['ID'],'f',m['Gmag'],'',m['Prob']))
csv.writer(open(D+'r22b_members.csv','w')).writerows(['dr3_id cluster kind G bprp prob'.split()]+mem); print('members',len(mem))
