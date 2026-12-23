"""Test Gaia DR4 transit candidates with TESS light curves (MAST: QLP, TESS-SPOC, SPOC). usage: vpt_tess.py GMAX [workers]  -> results/vpt/<source_id>.json, resumable, nothing kept on disk but the folded result"""
import csv, os, sys, json, io, time, urllib.request, urllib.parse, warnings, numpy as np, concurrent.futures as cf; warnings.filterwarnings('ignore')
from astropy.io import fits; from astropy.timeseries import BoxLeastSquares as BLS
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); OUT = R + '/results/vpt'; os.makedirs(OUT, exist_ok=True); U = {'User-Agent': 'python-client'}
def get(u, d=None, n=4, to=90):
    for k in range(n):
        try: return urllib.request.urlopen(urllib.request.Request(u, d, U), timeout=to).read()
        except Exception as e: err = e; time.sleep(4 * (k + 1))
    raise err
def mast(svc, par): return json.loads(get('https://mast.stsci.edu/api/v0/invoke', urllib.parse.urlencode(dict(request=json.dumps(dict(service=svc, params=par, format='json', pagesize=2000, page=1)))).encode()))['data']
def products(ra, de):
    L = mast('Mast.Caom.Filtered.Position', dict(columns='*', position=f'{ra}, {de}, 0.0017', filters=[dict(paramName='dataproduct_type', values=['timeseries']), dict(paramName='obs_collection', values=['HLSP', 'TESS']), dict(paramName='provenance_name', values=['QLP', 'TESS-SPOC', 'SPOC'])])); S = {}
    for r in L:
        u = r.get('dataURL') or ''; p = r['provenance_name']; s = r.get('sequence_number')
        if not u.endswith('.fits') or 'fast' in u or s is None: continue
        S.setdefault(int(s), {})[p] = (u, str(r['target_name']).replace('TIC', '').strip(), r.get('distance', 0))
    return S
def lc(u, p):
    with fits.open(io.BytesIO(get('https://mast.stsci.edu/api/v0.1/Download/file?uri=' + urllib.parse.quote(u))), memmap=False) as h:
        d = h[1].data; n = d.names; t = np.array(d['TIME'], float); f = np.array(d['PDCSAP_FLUX' if 'PDCSAP_FLUX' in n else 'SAP_FLUX'], float); q = np.array(d['QUALITY'])
    g = np.isfinite(t) & np.isfinite(f) & ((q & 0b1011111111111) == 0 if p != 'QLP' else q == 0); t, f = t[g], f[g] / np.nanmedian(f[g])
    if len(t) < 200: return None
    b = np.floor(t / (10 / 1440)); k = np.r_[0, np.nonzero(np.diff(b))[0] + 1]; c = np.diff(np.r_[k, len(t)]); return np.add.reduceat(t, k) / c, np.add.reduceat(f, k) / c
def flat(t, f, win):
    o = np.zeros(len(t)); s = np.r_[0, np.nonzero(np.diff(t) > .4)[0] + 1, len(t)]
    for a, b in zip(s[:-1], s[1:]):
        for i in range(a, b): j = slice(max(a, np.searchsorted(t, t[i] - win / 2)), min(b, np.searchsorted(t, t[i] + win / 2))); o[i] = np.median(f[j])
        e = (t[a:b] - t[a] < .3) | (t[b - 1] - t[a:b] < .3); o[a:b][e] = np.nan
    y = f / o; g = np.isfinite(y); s = 1.4826 * np.nanmedian(np.abs(y[g] - 1)); g &= y < 1 + 4 * s; g &= y > 1 - max(.06, 8 * s)      # deeper points are glitches or eclipsing binaries, not planets
    k = np.nonzero(g)[0]; z = y[k]; lone = (z < 1 - 4 * s) & (np.r_[1, z[:-1]] > 1 - 1.5 * s) & (np.r_[z[1:], 1] > 1 - 1.5 * s); g[k[lone]] = False; return t[g], y[g], s
def one(v):
    fn = f"{OUT}/{v['source_id']}.json"
    if os.path.exists(fn): return json.load(open(fn))
    P, D, dep = float(v['transit_period']), float(v['transit_duration']), float(v['transit_depth']) / 1.0857; S = products(v['ra'], v['dec']); X = []; prov = []; tic = None
    sec = sorted(S); sec = sec if len(sec) <= 8 else [sec[i] for i in np.unique(np.linspace(0, len(sec) - 1, 8).round().astype(int))]
    for s in sec:
        p = next(q for q in ('TESS-SPOC', 'SPOC', 'QLP') if q in S[s]); u, tic, _ = S[s][p]
        try: a = lc(u, p)
        except Exception as e: prov.append([s, p, repr(e)[:40]]); continue
        if a is None: continue
        t, y, sg = flat(*a, max(1., 5 * D)); X.append((t, y, np.full(len(t), sg))); prov.append([s, p, round(sg * 1e6)])
    if X: b = min(x[2][0] for x in X); X = [x for x in X if x[2][0] < max(3 * b, .003)]
    r = dict(id=v['source_id'], tic=tic, G=float(v['phot_g_mean_mag']), P=P, D=D, dep_gaia=dep, sectors=len(S), used=prov)
    if X:
        t, y, e = (np.concatenate(z) for z in zip(*X)); r['n'] = len(t); m = BLS(t, y, e); du = np.unique(np.clip([.04, .08, .13, .2, D], .03, .3)); best = {}
        for nm, h in (('P', 1), ('P/2', .5), ('2P', 2)):
            p0 = P * h; b = t[-1] - t[0]; w = min(.004, .002 + .0); dp = p0 ** 2 * .3 * .04 / max(b, 20) / p0; n = int(min(60000, 2 * w / max(dp / p0 * p0, 1e-9))) + 3; ps = p0 * np.linspace(1 - w, 1 + w, max(41, min(n, 40001))); dd = du[du < .4 * p0]
            if not len(dd): continue
            q = m.power(ps, dd, objective='snr'); i = int(np.argmax(q.power)); best[nm] = (float(q.depth_snr[i]), float(q.period[i]), float(q.transit_time[i]), float(q.duration[i]), float(q.depth[i]))
        first = X[0] if len(X) == 1 else tuple(np.concatenate(z) for z in zip(*X[-2:])); m2 = BLS(first[0], first[1], first[2]); ps = np.exp(np.linspace(np.log(.4), np.log(13), 26000)); q = m2.power(ps, [.06, .12, .2], objective='snr'); i = int(np.argmax(q.power)); r['blind'] = [float(q.depth_snr[i]), float(q.period[i]), float(q.depth[i])]
        nm = max(best, key=lambda k: best[k][0]); r['best'] = {k: [round(z, 6) for z in x] for k, x in best.items()}; sn, p1, t0, d1, de1 = best['P']; st = m.compute_stats(p1, d1, t0); r['odd'] = [float(z) for z in st['depth_odd']]; r['even'] = [float(z) for z in st['depth_even']]; r['half'] = [float(z) for z in st['depth_phased']]; ph = ((t - t0) / p1 + .5) % 1 - .5; b = np.linspace(-.5, .5, 101); k = np.digitize(ph, b) - 1; r['fold'] = [round(float(np.median(y[k == j]) - 1) * 1e6) if (k == j).sum() > 3 else None for j in range(100)]; r['ntr'] = int(np.sum(st['per_transit_count'] > 2))
    json.dump(r, open(fn, 'w')); return r
if __name__ == '__main__':
    G = float(sys.argv[1]); V = [v for v in csv.DictReader(open(R + '/data/gaia_dr4/vpt_clean.csv')) if float(v['phot_g_mean_mag']) < G]; print('targets', len(V), flush=True)
    with cf.ThreadPoolExecutor(int(sys.argv[2]) if len(sys.argv) > 2 else 3) as ex:
        J = {ex.submit(one, v): v for v in V}
        for j in cf.as_completed(J):
            try: r = j.result()
            except Exception as e: print('ERR', J[j]['source_id'], repr(e)[:100], flush=True); continue
            b = r.get('best', {}).get('P'); print(r['id'], 'TIC', r['tic'], 'G%.1f' % r['G'], 'P%.4f' % r['P'], 'Gaia depth %.1f ppt' % r['dep_gaia'], '| sectors', r['sectors'], '| TESS snr %.0f depth %.2f ppt P %.5f' % (b[0], b[4] * 1e3, b[1]) if b else 'no light curve', '| blind %.0f P %.4f %.1f ppt' % (r['blind'][0], r['blind'][1], r['blind'][2] * 1e3) if b else '', flush=True)
