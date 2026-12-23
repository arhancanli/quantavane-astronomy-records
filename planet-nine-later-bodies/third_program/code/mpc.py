import json,glob,collections
def unp(r):
    r=r.strip()
    return r
for p in sorted(glob.glob('data/mpc/*.json')):
    try: j=json.load(open(p))
    except Exception as e: print(p,'bad',open(p).read()[:150]); continue
    t=j[0].get('OBS80') if isinstance(j,list) else j.get('OBS80')
    if not t: print(p,str(j)[:200]); continue
    L=[l for l in t.split('\n') if len(l)>=80 and l[14] not in 'sv']; L.sort(key=lambda l:l[15:32])
    disc=[l for l in L if l[12]=='*']; refs=collections.Counter(l[72:77] for l in L); sites=collections.Counter(l[77:80] for l in L)
    print(p.split('/')[-1][:-5],'n',len(L),'first',L[0][15:25],'last',L[-1][15:25],'DISC',[ (l[15:32],l[32:55].strip(),l[65:71].strip(),l[72:77],l[77:80]) for l in disc][:1]); print('    refs',dict(refs),'sites',dict(sites))
