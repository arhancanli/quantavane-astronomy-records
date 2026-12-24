"""Download TESS light curves from MAST by position for blind.csv (-> lc/<label>.npz) and for ordinary field stars used only for made-up-pulse tests (-> ctl/C<label>.npz).
usage: fetch.py ctl N | fetch.py lc      resumable; two parallel requests at most; keeps only 10-minute bins of simple-aperture (sap) and corrected (cor) flux."""
import csv, io, json, os, sys, time, urllib.request, urllib.parse, warnings, threading, concurrent.futures as cf, numpy as np
warnings.filterwarnings('ignore'); from astropy.io import fits
R = os.path.dirname(os.path.abspath(__file__)); GATE = threading.Semaphore(2); T0 = 936.875   # J2017.5 as BJD-2457000
def get(u, d=None, n=6, to=60):
    err = None
    for k in range(n):
        t = time.time()
        try:
            with GATE: t = time.time(); z = urllib.request.urlopen(urllib.request.Request(u, d, {'User-Agent': 'python-client'}), timeout=[15, 20, 30, 45, 60, 90][k]).read()
            print(time.strftime('%H:%M:%S'), 'ok %.0fs %d kB try %d' % (time.time() - t, len(z) / 1e3, k), 'query' if d else u[-45:], file=open(R + '/logs/http.log', 'a')); return z
        except Exception as e:
            if getattr(e, 'code', 0) in (400, 404): raise
            err = e; print(time.strftime('%H:%M:%S'), 'bad %.0fs' % (time.time() - t), repr(e)[:60], 'query' if d else u[-45:], file=open(R + '/logs/http.log', 'a')); time.sleep(1.5 * (k + 1))
    raise err
def mast(svc, par, ps=2000): return json.loads(get('https://mast.stsci.edu/api/v0/invoke', urllib.parse.urlencode(dict(request=json.dumps(dict(service=svc, params=par, format='json', pagesize=ps, page=1)))).encode()))['data']
def listing(ra, de):
    L = mast('Mast.Caom.Filtered.Position', dict(columns='*', position=f'{ra}, {de}, 0.002', filters=[dict(paramName='dataproduct_type', values=['timeseries']), dict(paramName='obs_collection', values=['HLSP', 'TESS']), dict(paramName='provenance_name', values=['QLP', 'TESS-SPOC', 'SPOC'])])); S = {}
    for r in L:
        u = r.get('dataURL') or ''; s = r.get('sequence_number'); p = r['provenance_name']
        if not u.endswith('lc.fits') or 'fast' in u or s is None or r.get('t_min') is None: continue
        if float(r['t_max']) - float(r['t_min']) > 45: continue
        d = float(r.get('distance') or 0); a = S.setdefault(int(s), {})
        if p not in a or d < a[p][1]: a[p] = (u, d, float(r['t_min']) - 56999.5, float(r['t_max']) - 56999.5)
    return S
TM = {}
def times():                        # start and end of each sector, read off the light curves already here, linear in between
    import glob
    for f in glob.glob(R + '/lc/H*.npz') + glob.glob(R + '/ctl/C*.npz'):
        z = np.load(f)
        for k in z.files:
            if k[0] == 't': a, b = z[k][0], z[k][-1]; q = TM.get(int(k[1:]), (9e9, 0)); TM[int(k[1:])] = (min(a, q[0]), max(b, q[1]))
def span(s):
    if not TM: times()
    if s in TM: return TM[s]
    k = sorted(TM); a = float(np.interp(s, k, [TM[x][0] for x in k])); return a, a + 25
def listing2(ra, de, G):
    """same information without the stalled position query: TIC number from the catalogue cone, sectors from TESScut, file names built from the fixed MAST pattern"""
    L = mast('Mast.Catalogs.Filtered.Tic.Position', dict(columns='ID,ra,dec,Tmag', ra=ra, dec=de, radius=.004, filters=[dict(paramName='Tmag', values=[dict(min=0, max=G + 1.5)])])); L = [x for x in L if x.get('Tmag') is not None]
    if not L: return {}, None
    m = min(L, key=lambda x: np.hypot((x['ra'] - ra) * np.cos(np.radians(de)), x['dec'] - de) * 3600 + 5 * max(abs(x['Tmag'] - G) - .5, 0)); tic = f"{int(m['ID']):016d}"; p4 = '/'.join(tic[i:i + 4] for i in (0, 4, 8, 12))
    sec = sorted({int(x['sector']) for x in json.loads(get(f'https://mast.stsci.edu/tesscut/api/v0.1/sector?ra={ra}&dec={de}'))['results']}); S = {}
    for s in sec: a, b = span(s); S[s] = {'TESS-SPOC': (f'mast:HLSP/tess-spoc/s{s:04d}/target/{p4}/hlsp_tess-spoc_tess_phot_{tic}-s{s:04d}_tess_v1_lc.fits', 0, a, b), 'QLP': (f'mast:HLSP/qlp/s{s:04d}/{p4}/hlsp_qlp_tess_ffi_s{s:04d}-{tic}_tess_v01_llc.fits', 0, a, b)}
    return S, tic
def star2(name, ra, de, G, P, tp, fn):
    if os.path.exists(fn): return 'have'
    S, tic = listing2(ra, de, G); D = {}; meta = dict(name=name, nsec=len(S), all=sorted(S), used=[], via='tic'); bad = 0
    while S and len(meta['used']) < 4 and bad < 8:
        got = [u[0] for u in meta['used']]; pick = [s for s, *_ in choose(S, P, tp, 4 - len(got))]
        for s in pick:
            r = None
            for p in ('TESS-SPOC', 'QLP'):
                try: r = load(S[s][p][0], p)
                except Exception as e:
                    if getattr(e, 'code', 0) not in (400, 404): raise
                    continue
                if r is not None: break
            S.pop(s)
            if r is None: bad += 1; continue
            D[f't{s}'], D[f's{s}'], D[f'c{s}'] = (x.astype('f8') for x in r[:3]); meta['used'].append([s, p, round(r[3], 4), r[4], len(r[0])])
    if not D: return 'no light curve ' + str(tic)
    np.savez_compressed(fn + '.tmp.npz', meta=json.dumps(meta), **D); os.replace(fn + '.tmp.npz', fn); return 'tic ' + json.dumps(meta['used'])
def choose(S, P, tp, k=4):
    rank = {'TESS-SPOC': 1., 'SPOC': .9, 'QLP': 0.}; C = {}
    for s, a in S.items():
        p = max(a, key=lambda q: rank[q]); u, d, x, y = a[p]; n = int(np.floor((y - .5 - T0 - tp) / P) - np.ceil((x + .5 - T0 - tp) / P) + 1)
        C[s] = (p, u, min(n, 3), int((x - 1300) // 180), rank[p])
    pick = []
    while len(pick) < min(k, len(C)):
        yr = [C[s][3] // 2 for s in pick]; hf = [C[s][3] for s in pick]
        s = max((s for s in C if s not in pick), key=lambda s: 1.0 * C[s][2] + 2.0 * (C[s][3] // 2 not in yr) + .5 * (C[s][3] not in hf) + 1.0 * C[s][4] + 1e-3 * s); pick.append(s)
    return [(s,) + C[s][:2] for s in sorted(pick)]
def load(u, p):
    with fits.open(io.BytesIO(get('https://mast.stsci.edu/api/v0.1/Download/file?uri=' + urllib.parse.quote(u), to=120)), memmap=False) as h:
        d = h[1].data; n = d.names; t = np.array(d['TIME'], float); q = np.array(d['QUALITY']).astype(np.int64); sap = np.array(d['SAP_FLUX'], float); crowd = float(h[1].header.get('CROWDSAP') or np.nan)
        c = next((x for x in ('PDCSAP_FLUX', 'SYS_RM_FLUX') if x in n), None); cor = np.array(d[c], float) if c else sap.copy()
    ok = (q & (17087 | 4096)) == 0
    if p == 'QLP' and np.mean(q == 0) > .4: ok = q == 0
    g = ok & np.isfinite(t) & np.isfinite(sap) & (sap > 0); 
    if g.sum() < 300: return None
    t, sap, cor = t[g], sap[g], cor[g]; b = np.floor(t * 144); k = np.r_[0, np.nonzero(np.diff(b))[0] + 1]; m = np.diff(np.r_[k, len(t)]); av = lambda x: np.add.reduceat(x, k) / m
    cc = av(cor); return av(t), av(sap) / np.nanmedian(sap), cc / np.nanmedian(cc), crowd, c or 'none'
def star(name, ra, de, P, tp, fn, extra={}):
    if os.path.exists(fn): return 'have'
    S = listing(ra, de); D = {}; meta = dict(name=name, nsec=len(S), all=sorted(S), used=[], **extra)
    for s, p, u in choose(S, P, tp):
        try: r = load(u, p)
        except Exception as e: meta['used'].append([s, p, 'ERR ' + repr(e)[:50]]); continue
        if r is None: continue
        D[f't{s}'], D[f's{s}'], D[f'c{s}'] = (x.astype('f8') for x in r[:3]); meta['used'].append([s, p, round(r[3], 4), r[4], len(r[0])])
    np.savez_compressed(fn + '.tmp.npz', meta=json.dumps(meta), **D); os.replace(fn + '.tmp.npz', fn); return json.dumps(meta['used'])
def control(r):
    """an ordinary TIC star 0.1-1.5 deg away, of similar brightness; it borrows the orbit of the blind star it stands next to"""
    fn = f"{R}/ctl/C{r['label']}.npz"
    if os.path.exists(fn): return 'have'
    G = float(r['G']); L = mast('Mast.Catalogs.Filtered.Tic.Position', dict(columns='ID,ra,dec,Tmag,Teff,objType', ra=float(r['ra']), dec=float(r['dec']), radius=1.5, filters=[dict(paramName='Tmag', values=[dict(min=G - .8, max=G + .7)]), dict(paramName='objType', values=['STAR'])]))
    ra0, de0 = np.radians(float(r['ra'])), np.radians(float(r['dec']))
    for x in L: a, d = np.radians(x['ra']), np.radians(x['dec']); x['sep'] = float(np.degrees(np.arccos(np.clip(np.sin(d) * np.sin(de0) + np.cos(d) * np.cos(de0) * np.cos(a - ra0), -1, 1))))
    L = [x for x in L if .15 < x['sep'] < 2]; L.sort(key=lambda x: (abs((x.get('Teff') or 5000) - min(float(r['teff']), 9500)) > 1500, x['sep']))
    if not L: return 'no neighbour star'
    return star('C' + r['label'], L[0]['ra'], L[0]['dec'], float(r['P']), float(r['tp_days_after_J2017p5_TCB']), fn, dict(Tmag=L[0]['Tmag'], Teff=L[0].get('Teff'), sep=L[0]['sep'], ra=L[0]['ra'], dec=L[0]['dec']))
if __name__ == '__main__':
    V = list(csv.DictReader(open(R + '/blind.csv'))); print('START', sys.argv[1:], time.strftime('%H:%M:%S'), flush=True)
    if sys.argv[1] == 'ctl': W = [V[i] for i in np.random.default_rng(20261223).permutation(100)[:int(sys.argv[2])]]; f = control
    else: W = V; f = lambda r: star(r['label'], float(r['ra']), float(r['dec']), float(r['P']), float(r['tp_days_after_J2017p5_TCB']), f"{R}/lc/{r['label']}.npz")
    with cf.ThreadPoolExecutor(2) as ex:
        J = {ex.submit(f, r): r['label'] for r in W}
        for j in cf.as_completed(J):
            try: print(J[j], j.result(), flush=True)
            except Exception as e: print(J[j], 'FAIL', repr(e)[:120], flush=True)
    print('RESULT done', time.strftime('%H:%M:%S'), flush=True)
