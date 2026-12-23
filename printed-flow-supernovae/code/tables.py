"""reads the logs and writes data/results_by_treatment.csv, data/odds.csv, data/chance.csv. No number is typed by hand."""
import re,json,os,csv
B=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/'; L=lambda f: open(B+'logs/%s.txt'%f).read().splitlines(); R=[]
def add(prog,when,name,n,v,e,b): R.append([prog,when,' '.join(name.split()),int(n),round(float(v)),round(float(e)),'' if b is None else '%.2f'%float(b)])
for l in L('first_run'):
    m=re.match(r'(.*?) (\{.*\})$',l)
    if m: d=json.loads(m[2]); add('first','listed in the rule',m[1],d['n'],d['along'],d['err'],d['lnB'])
for l in L('first_after'):
    m=re.match(r'(.*?)\s+n\s+(\d+) lnB\s+(-?[\d.]+) along\s+(-?\d+) \+-\s+(\d+)',l)
    if m: add('first','after opening',m[1],m[2],m[4],m[5],m[3])
for f in ('third_main','third_nulls','third_ztf','third_cf4','third_free_of_ztf'):
    if not os.path.exists(B+'logs/%s.txt'%f): continue
    for l in L(f):
        m=re.match(r'(.*?)\s+(?:n\s+)?(\d+)(?: \(cut \d+ at 4 sigma\))?\s+lnB\s+(-?[\d.]+) (?:\| )?sphere(?: along)?\s+(-?\d+) \+-\s+(\d+)',l)
        if m: add('third','after opening',m[1],m[2],m[4],m[5],m[3])
w=csv.writer(open(B+'data/results_by_treatment.csv','w')); w.writerow(['program','when','treatment','supernovae','speed_kms','error_kms','lnB_printed_against_ordinary']); w.writerows(R)
O=[]
for l in L('third_map'):
    m=re.match(r'lnB printed flow against, same inside map on both sides, (.+?) R ([\d.]+) ext rms per axis (\d+) \| (.*)',l)
    if m:
        for x in m[4].split(' | '): q=re.match(r'map x([\d.]+): ordinary outside flow (-?[\d.]+), published outside flow 154\+-23 (-?[\d.]+), both wide (-?[\d.]+)',x); O.append([m[1],m[2],m[3],q[1],q[2],q[3],q[4]])
if O: w=csv.writer(open(B+'data/odds.csv','w')); w.writerow(['sample','map_ends_at_Mpc_h','outside_flow_rms_per_axis_kms','strength_of_map','lnB_against_ordinary_outside_flow','lnB_against_published_outside_flow_154_23','lnB_against_published_outside_flow_ordinary_width']); w.writerows(O)
C=[]; names=dict(N0='ordinary universe, no map',N1a='map inside, ordinary flow from outside',N1a_half='half the map inside, ordinary flow from outside',N1b='map with its published external flow, +- 23 per axis',N1c='map with its published external flow, ordinary width')
for l in L('third_nulls'):
    m=re.match(r'chance in (\d+) skies of (\S+)\s*: lnB>=real ([\d.]+)  speed>=real ([\d.]+)  mean speed (-?\d+) scatter (\d+)',l)
    if m: C.append([names[m[2]],m[1],m[3],m[4],m[5],m[6]])
w=csv.writer(open(B+'data/chance.csv','w')); w.writerow(['universe','skies','share_with_lnB_at_least_real','share_with_speed_at_least_real','mean_speed_kms','scatter_kms']); w.writerows(C)
print('treatments',len(R),'odds',len(O),'chance',len(C))
