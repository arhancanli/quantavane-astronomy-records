"""pixcheck.py [maxstars]: TESScut 11x11 pixel check for every star in results/all_pass.csv (resumable -> paper/pixels.jsonl, one line per star and sector).
Per pixel (1-h bins): polynomial per TESS segment + the pulse shape fitted by hb_test (fixed). The pulse-amplitude image is fitted with one round Gaussian.
d = distance pulse position to the catalogue position of the star (cutout WCS); dimg = distance to the same fit on the star image."""
import sys, os, io, json, csv, zipfile, time, urllib.request, warnings; warnings.filterwarnings('ignore')
P0 = os.path.dirname(os.path.abspath(__file__)); H = os.path.dirname(P0); sys.path.insert(0, H + '/code')
import numpy as np, hb_test as T, summary as S; from astropy.io import fits; from astropy.wcs import WCS; from scipy.optimize import least_squares
def get(u, to=200):
    for k in range(3):
        try: return urllib.request.urlopen(urllib.request.Request(u, headers={'User-Agent': 'python-client'}), timeout=to).read()
        except Exception as x: err = x; time.sleep(8 * (k + 1))
    raise err
def cone(ra, de):
    q = json.dumps(dict(service='Mast.Catalogs.GaiaDR3.Cone', params=dict(ra=ra, dec=de, radius=63 / 3600), format='json', pagesize=500, page=1)); import urllib.parse
    d = json.loads(get('https://mast.stsci.edu/api/v0/invoke?request=' + urllib.parse.quote(q), 60)); out = []
    for x in d['data']:
        if x.get('phot_g_mean_mag') is None: continue
        dx, dy = (x['ra'] - ra) * np.cos(np.radians(de)) * 3600, (x['dec'] - de) * 3600; out.append([round(float(np.hypot(dx, dy)), 2), round(float(x['phot_g_mean_mag']), 2), round(dx, 2), round(dy, 2), str(x['source_id'])])
    return sorted(out)
def gfit(J, E, px, py):
    yy, xx = np.mgrid[:11, :11]; co = np.hypot(xx - px, yy - py) < 4.0; w = 1 / np.maximum(E, np.nanmedian(E) * .2)
    f = lambda q: ((q[0] * np.exp(-.5 * ((xx - q[1]) ** 2 + (yy - q[2]) ** 2) / q[3] ** 2) + q[4] - J) * w)[co]; best = None
    for x0, y0 in ((px, py), (px + 1.2, py), (px - 1.2, py), (px, py + 1.2), (px, py - 1.2)):
        r = least_squares(f, [J[co][np.argmax(np.abs(J[co]))], x0, y0, .9, 0], bounds=([-np.inf, px - 4, py - 4, .5, -np.inf], [np.inf, px + 4, py + 4, 1.8, np.inf]), x_scale=[max(np.abs(J[co]).max(), 1e-9), 1, 1, 1, max(np.abs(J[co]).max(), 1e-9)])
        if best is None or r.cost < best.cost: best = r
    n = co.sum() - 5; C = np.linalg.pinv(best.jac.T @ best.jac) * max(2 * best.cost / n, 1); return best.x, np.sqrt(np.diag(C))
def motion(r, sec, t):
    import vpt_tess as V, urllib.parse
    p = T.PR[r['id']][1].get(str(sec), {}) if r['id'] in T.PR else {}; u = p.get('TESS-SPOC') or p.get('SPOC')
    if u is None: q = V.products(r['ra'], r['de']).get(sec, {}); q = q.get('TESS-SPOC') or q.get('SPOC'); u = q[0] if q else None
    if u is None: raise RuntimeError('no POS_CORR file')
    with fits.open(io.BytesIO(get('https://mast.stsci.edu/api/v0.1/Download/file?uri=' + urllib.parse.quote(u))), memmap=False) as h: d = h[1].data; a = np.array(d['TIME'], float); m = [np.array(d[c], float) for c in ('POS_CORR1', 'POS_CORR2')]
    o = []
    for z in m:
        g = np.isfinite(a) & np.isfinite(z); k = np.floor(a[g] * 24); i = np.r_[0, np.nonzero(np.diff(k))[0] + 1]; n = np.diff(np.r_[i, g.sum()]); o.append(np.interp(t, np.add.reduceat(a[g], i) / n, np.add.reduceat(z[g], i) / n))
    return o
def star(v, r, sec, point=False):
    sid = r['id']; z = np.load(f'{H}/data/lc/{sid}.npz'); y = z[v['nm']].astype(float); F = T.Fit(z['t'], y, z['sec'], r['e'], r['w']); f, c, x, mod, res = F.f(v['P'], v['T0'], True); tide = np.array([np.interp(F.ph, F.ph, b) for b in F.B]).T @ c
    Z = zipfile.ZipFile(io.BytesIO(get(f"https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={r['ra']}&dec={r['de']}&y=11&x=11&sector={sec}")))
    with fits.open(io.BytesIO(Z.read(Z.namelist()[0])), memmap=False) as h: t = np.array(h[1].data['TIME'], float); X = np.array(h[1].data['FLUX'], 'f4'); Q = np.array(h[1].data['QUALITY']); wc = WCS(h[2].header)
    px, py = [float(q) for q in wc.all_world2pix([[r['ra'], r['de']]], 0)[0]]; g = np.isfinite(t) & ((Q & 0b1011111111111) == 0) & (np.nansum(X, (1, 2)) > 0); t, X = t[g], np.nan_to_num(X[g]); k = np.r_[0, np.nonzero(np.diff(np.floor(t * 24)))[0] + 1]; m = np.diff(np.r_[k, len(t)]); t = np.add.reduceat(t, k) / m; X = np.add.reduceat(X, k, axis=0) / m[:, None, None]
    ph = ((t - v['T0']) / v['P'] + .5) % 1 - .5; mm = np.interp(ph, F.ph, tide); mm -= np.median(mm); pp = np.ptp(np.interp(np.linspace(-.5, .5, 2000), F.ph, tide)); n = len(t); f = X.reshape(n, -1); bg = np.median(np.sort(f, 1)[:, :25], 1); f = f - bg[:, None]; I = np.median(f, 0)
    cut = np.r_[0, np.nonzero(np.diff(t) > .6)[0] + 1, n]; B = [mm]; ok = np.zeros(n, bool)
    for a, b in zip(cut[:-1], cut[1:]):
        if t[b - 1] - t[a] < 2.5: continue
        ok[a:b] = (t[a:b] > t[a] + .15) & (t[a:b] < t[b - 1] - .1); u = np.linspace(-1, 1, b - a)
        for p in range(4): q = np.zeros(n); q[a:b] = u ** p; B.append(q)
    if point: B += [z - np.mean(z) for z in motion(r, sec, t)]
    B = np.array(B).T; B = B / np.r_[1, np.abs(B[:, 1:]).max(0) + 1e-12]; w = ok.astype(float)
    for _ in range(4): c, *_ = np.linalg.lstsq(B * w[:, None], f * w[:, None], rcond=None); e = np.abs(f - B @ c).max(1); w = ok * (e < 6 * np.median(e[ok])).astype(float)
    rs = (f - B @ c)[w > 0]; s1 = np.sqrt(np.linalg.pinv((B * w[:, None]).T @ (B * w[:, None]))[0, 0]) * rs.std(0) * 2.0   # x2: 1-h points are correlated
    A, E = (c[0] * pp).reshape(11, 11), (s1 * pp).reshape(11, 11); I = I.reshape(11, 11); qa, ea = gfit(A, E, px, py); qi, ei = gfit(I, np.maximum(np.sqrt(np.abs(I)), I.max() * .01), px, py); np.savez_compressed(f'{P0}/pix/{sid}_{sec}.npz', A=A.astype('f4'), E=E.astype('f4'), I=I.astype('f4'), px=px, py=py, qa=qa, qi=qi)
    s = 21. ; er = float(np.hypot(ea[1], ea[2]) / np.sqrt(2) * s); return dict(id=sid, sec=int(sec), snr=round(float(qa[0] / ea[0]), 1), d=round(float(np.hypot(qa[1] - px, qa[2] - py) * s), 1), dimg=round(float(np.hypot(qa[1] - qi[1], qa[2] - qi[2]) * s), 1), dstar=round(float(np.hypot(qi[1] - px, qi[2] - py) * s), 1), err=round(er, 1), sig=round(float(qa[3]), 2), x=round(float((qa[1] - px) * s), 1), y=round(float((qa[2] - py) * s), 1), depth=round(float(qa[0] * qa[3] ** 2 / (qi[0] * qi[3] ** 2) * 1e6)), n=int(w.sum()), Imax=round(float(I.max())))
def order(v, r, k=2):
    z = np.load(f"{H}/data/lc/{r['id']}.npz"); y = z[v['nm']].astype(float); F = T.Fit(z['t'], y, z['sec'], r['e'], r['w']); f, c, x, mod, res = F.f(v['P'], v['T0'], True); tide = np.array(F.B).T @ c; o = []
    for s in np.unique(z['sec']):
        q = z['sec'] == s; t = z['t'][q]; m = np.interp(((t - v['T0']) / v['P'] + .5) % 1 - .5, F.ph, tide); cut = np.r_[0, np.nonzero(np.diff(t) > .6)[0] + 1, len(t)]; p = 0
        for a, b in zip(cut[:-1], cut[1:]):
            if t[b - 1] - t[a] > 2.5: u = np.linspace(-1, 1, b - a); p += np.sum((m[a:b] - np.polyval(np.polyfit(u, m[a:b], 3), u)) ** 2)
        o.append((-p * (1.6 if s < 27 else 1.3 if s < 56 else 1), int(s)))
    return [s for _, s in sorted(o)][:k]
if __name__ == '__main__':
    for fl in ('ranked.csv',): S.Q.update({q['source_id']: q for q in csv.DictReader(open(H + '/data/' + fl))})
    L = [a for a in csv.DictReader(open(H + '/results/all_pass.csv')) if a['eye'] and not a['eye'].startswith('no')]; L.sort(key=lambda a: 0 if a['eye'].startswith('yes') else 1 if a['eye'].startswith('maybe') else 2 if a['eye'].startswith('prob') else 3)
    R = {(j := json.loads(l))['id']: j for l in open(H + '/results/new.jsonl')}; fo = P0 + '/pixels.jsonl'; fn = P0 + '/neighbours.json'; D = {((j := json.loads(l))['id'], j['sec']) for l in open(fo)} if os.path.exists(fo) else set(); N = json.load(open(fn)) if os.path.exists(fn) else {}; t0 = time.time(); print('START', time.ctime(), len(L), flush=True); mx = int(sys.argv[1]) if len(sys.argv) > 1 else 10 ** 9; c = 0
    def second_look():
        # second look with the camera motion, only for stars the frozen rule leaves open
        PX = {}; fo2 = P0 + '/pixels_motion.jsonl'; D2 = {((j := json.loads(l))['id'], j['sec']) for l in open(fo2)} if os.path.exists(fo2) else set()
        for l in open(fo): q = json.loads(l); PX.setdefault(q['id'], []).append(q)
        for a in [a for a in L if a['eye'].startswith('yes')]:
            sid = a['source_id']; g = [(q['d'], np.hypot(q['err'], 4.)) for q in PX.get(sid, []) if q['snr'] >= 3 and q['err'] <= 12]; off = [d - 21 > 2 * z for d, z in g]
            if g and any(d <= 21 for d, z in g) and not any(off): continue
            r = R[sid]; r['ra'], r['de'] = float(a['ra']), float(a['dec']); v = S.verdict(r)
            for sec in order(v, r, 3):
                if (sid, sec) in D2: continue
                try: q = star(v, r, sec, True)
                except Exception as x: print('FAIL2', sid, sec, repr(x)[:120], flush=True); continue
                open(fo2, 'a').write(json.dumps(q) + '\n'); print('MOTION', round(time.time() - t0), a['cls'], a['eye'][:12], q, flush=True)
    for rnd in (0, 1, 2):   # 2 = first sector of the class C stars, last
        if rnd == 2: second_look()
        for a in L:
            if c >= mx: break
            sid = a['source_id']; r = R[sid]; r['ra'], r['de'] = float(a['ra']), float(a['dec']); v = S.verdict(r)
            if sid not in N:
                try: N[sid] = cone(r['ra'], r['de']); json.dump(N, open(fn, 'w'))
                except Exception as x: print('CONE FAIL', sid, repr(x)[:80], flush=True)
            o = order(v, r)
            yes = a['eye'].startswith('yes'); k = 0 if rnd == 2 else rnd
            if yes == (rnd == 2) or k >= len(o) or (sid, o[k]) in D: continue
            c += 1
            try: q = star(v, r, o[k])
            except Exception as x: print('FAIL', sid, o[k], repr(x)[:120], flush=True); continue
            q['nm'] = v['nm']; open(fo, 'a').write(json.dumps(q) + '\n'); print(round(time.time() - t0), a['cls'], a['eye'][:12], q, flush=True)
    print('RESULT pixcheck done', c, time.ctime(), flush=True)
