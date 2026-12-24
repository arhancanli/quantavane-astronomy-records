import re,sys
def tabs(f):
    out={}; name=None; cols=[]; state=0
    for l in open(f,errors='replace'):
        l=l.rstrip('\n')
        if l.startswith('#Name:'): name=l[6:].strip(); cols=[]; desc={}; state=0; continue
        if l.startswith('#Column'): p=l.split('\t'); cols.append(p[1]); desc[p[1]]=(p[2] if len(p)>2 else '')+' '+(p[3] if len(p)>3 else ''); state=1; continue
        if l.startswith('#') or not cols: continue
        if re.fullmatch(r'[-\t ]+',l) and '-' in l: state=2; out.setdefault(name,(dict(desc),[])); continue
        if state==2 and l.strip(): v=l.split('\t'); v+=['']*(len(cols)-len(v)); out[name][1].append(dict(zip(cols,[x.strip() for x in v])))
    return out
if __name__=='__main__':
    D='vz/'
    for k in('2892392575274649344','1380673144890260992','467247125611947904','1830498294007202304'):
        T=tabs(D+k+'.tsv'); print(k,{n:len(v[1]) for n,v in T.items()})
    print([ (c,d[:95]) for c,d in tabs(D+'1830498294007202304.tsv')['III/286/allvis'][0].items() if re.search(r'SNR|SFlag|JD|RV|Helio|VLSR|Chi|Comp|FWHM|vsini|Teff|BC|bary|log',c,re.I)])
