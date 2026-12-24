import json,csv,collections
C={r['gaia_dr4']:r for r in csv.DictReader(open('candidates.csv'))}; T=json.load(open('sharp/an_main.json'))+json.load(open('sharp/an_lam.json')); G=collections.defaultdict(list)
for t in T:
    i=t['tag'].split('_')[0]
    if 'ew' in t and t['ew']==t['ew'] and 0<t['ew']<5000: G[i].append(t)
    elif i not in G: G[i]=[]
w=csv.writer(open('sharp_verdicts.csv','w')); w.writerow('gaia_dr4,name,z,spectra,beta_uv,beta_opt,Ha_rest_EW,Ha_FWHM_kms,Ha/Hb_min,NII/Ha,NeV_sigma,absorption,W2-W3,gaia_var,verdict'.split(','))
KN={'3887237082699390080':'known dot J1025+1402','3875607960529510272':'known dot J1022+0841','1340670712848310912':'known dot J1717+3807','1920925845419783680':'new dot A (V shape not measurable)'}; n=collections.Counter()
for i,L in G.items():
    c=C[i]; 
    if not L: w.writerow([i,c['name'],'',len(L)]+['']*10+['line is not H-alpha (printed redshift %s)'%(c['desi'] or c['simbad'])[:40]]); n['not Ha']+=1; continue
    L.sort(key=lambda t:-(t.get('npix',0))); s=[t for t in L if 'LAMOST' not in t['tag']] or L; t=s[0]; f=lambda k,q=1: round(t[k],q) if t.get(k)==t.get(k) and t.get(k) is not None else ''
    dot=(t['b_uv']<0 and t['b_opt']>0 and (t.get('nev_sn') or 0)<4); v=KN.get(i) or ('DOT-LIKE' if dot and t['fwhm']<2500 else 'reddened Seyfert or quasar: '+', '.join(x for x,y in(('ultraviolet red, no V',t['b_uv']>=0),('[Ne V]',(t.get('nev_sn') or 0)>=4),('line too broad',t['fwhm']>3000),('blue optical',t['b_opt']<=0)) if y))
    n[v.split(':')[0]]+=1; w.writerow([i,c['name'],round(t['z'],4),len(L),f('b_uv'),f('b_opt'),f('ew',0),f('fwhm',0),f('dec_min'),f('n2_all',2),f('nev_sn'),'yes' if t.get('absorb') else 'no',c['W2-W3'],c['gaia_var_class'],v])
print(n)
