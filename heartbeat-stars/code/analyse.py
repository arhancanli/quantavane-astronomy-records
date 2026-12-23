"""analyse.py : one record per star that passed the frozen rule or was called probable (results/*.jsonl -> paper/stars.json, build/sheet*.png).
Results of the full search (Kaggle kernel hb-full, results.jsonl) are added when the file is put at results/full/results.jsonl; missing light curves are downloaded by hb_test.load.
Per star: verdict of summary.py, tide scaled to closest approach, folded curve with ALL points, eclipse search, harmonics of the orbit outside the pulse."""
import sys, os, json, csv, glob, warnings; warnings.filterwarnings('ignore')
P0 = os.path.dirname(os.path.abspath(__file__)); H = os.path.dirname(P0); sys.path.insert(0, H + '/code')
import numpy as np, hb_test as T, summary as S
Q = {q['source_id']: q for q in csv.DictReader(open(H + '/data/ranked.csv'))}
for f in glob.glob(H + '/results/full/ranked*.csv'): Q.update({q['source_id']: q for q in csv.DictReader(open(f))})
S.Q.update(Q)
def fold(r, v):
    """all points: y - segment polynomials (fitted on the points the test kept) ; model ; time"""
    z = np.load(f"{H}/data/lc/{r['id']}.npz"); t, y, sec = z['t'], z[v['nm']].astype(float), z['sec']; F = T.Fit(t, y, sec, r['e'], r['w']); f, c, x, mod, res = F.f(v['P'], v['T0'], True); full = np.array(F.B).T @ c; full -= np.median(full); tide = np.array(F.B[1:]).T @ c[1:]
    ph = ((t - v['T0']) / v['P'] + .5) % 1 - .5; m = np.interp(ph, F.ph, full); cut = np.r_[0, np.nonzero((np.diff(t) > .6) | (np.diff(sec) != 0))[0] + 1, len(t)]; g = np.full(len(t), np.nan); seg = np.full(len(t), -1); kept = np.isin(t, F.t)
    for n, (a, b) in enumerate(zip(cut[:-1], cut[1:])):
        k = kept[a:b]
        if k.sum() < 30: continue
        u = 2 * (t[a:b] - t[a]) / (t[b - 1] - t[a]) - 1; L = t[b - 1] - t[a]; d = 3 if L > 8 else 2 if L > 4 else 1; w = k.astype(float)
        for _ in range(3): p = np.polynomial.legendre.legfit(u, (y - m)[a:b], d, w=w); rr = (y - m)[a:b] - np.polynomial.legendre.legval(u, p); w = k * (np.abs(rr) < 4 * 1.4826 * np.median(np.abs(rr[k])) + 1e-9)
        g[a:b] = rr; seg[a:b] = n
    ok = np.isfinite(g); return t[ok], ph[ok], g[ok], m[ok], sec[ok], seg[ok], F, full, tide, c
def eclipse(ph, g, t, v):
    w = max(1.5 / 24 / v['P'], .004); b = np.arange(-.5, .5, w / 2); out = []; med = []
    pas = np.round((t - v['T0']) / v['P'])
    for x in b:
        q = np.abs((ph - x + .5) % 1 - .5) < w / 2; med.append(np.median(g[q]) if q.sum() >= 3 and len(np.unique(pas[q])) >= 2 else np.nan)
    med = np.array(med); s = 1.4826 * np.nanmedian(np.abs(med - np.nanmedian(med))) + 1e-7
    for i in np.argsort(np.where(np.isfinite(med), med, 9)):
        if not np.isfinite(med[i]) or any(abs((b[i] - o[0] + .5) % 1 - .5) < .06 for o in out) or len(out) >= 2: continue
        d = np.abs((b - b[i] + .5) % 1 - .5); near = (d > .035 + w) & (d < .1 + w); base = np.nanmedian(med[near]); dep = base - med[i]; half = np.nanmax(np.where((med < base - .5 * dep) & (d < .1), d, 0)); sh = 1.4826 * np.nanmedian(np.abs(med[near] - base)) + 1e-7
        if dep > 7 * max(s, sh) and half < .035 + w: out.append((float(b[i]), float(dep * 1e6), float(2 * half)))
        if len(out) == 0 and dep < 3 * s: break
    return out
def harm(t, ph, g, sec, v, wid, ecl):
    q = np.abs(ph) > max(.08, .8 * wid)
    for x, d, h in ecl: q &= np.abs((ph - x + .5) % 1 - .5) > h / 2 + .015
    t, g, sec = t[q], g[q].copy(), sec[q]
    if len(t) < 200: return None
    s = 1.4826 * np.median(np.abs(g - np.median(g))); g = np.clip(g, -5 * s, 5 * s); P = v['P']; tau = t - v['T0']; nmx = int(min(9.5 * P, 120)); n = np.arange(4, nmx + 1); fr = np.arange(2, nmx + 1, .1)
    A = np.array([abs(np.sum((g - g.mean()) * np.exp(-2j * np.pi * f / P * tau))) * 2 / len(g) for f in fr]); An = np.array([abs(np.sum((g - g.mean()) * np.exp(-2j * np.pi * k / P * tau))) * 2 / len(g) for k in n]); R = []
    for k, a in zip(n, An):
        off = np.abs(fr - k) ; loc = A[(off < 3.5) & (np.abs(fr - np.round(fr)) > .15)]; nb = [An[j] for j in (k - 5, k - 3) if 0 <= j < len(An)]; zz = [(np.mean(g[sec == s] * np.exp(-2j * np.pi * k / P * tau[sec == s])) * 2) for s in np.unique(sec) if (sec == s).sum() > 80]; co = abs(np.sum(zz)) / (np.sum(np.abs(zz)) + 1e-12); mn = min(np.abs(zz)) / max(a, 1e-12) if zz else 0
        R.append((float(a / np.median(loc)), int(k), float(a * 1e6), float(a / max(nb + [1e-9])), float(co), len(zz), float(mn)))
    R.sort(reverse=True); j = int(np.argmax(np.where(fr > 3.5, A, 0))); return dict(top=[[round(y, 3) for y in x] for x in R[:4]], peak=[round(float(fr[j]), 2), round(float(A[j] * 1e6), 1)], spec=[An.tolist()])
if __name__ == '__main__':
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    RES = [json.loads(l) for f in [H + '/results/new.jsonl'] + sorted(glob.glob(H + '/results/full/*.jsonl')) for l in open(f)]; R = {r['id']: r for r in RES}
    A = {a['source_id']: a for a in csv.DictReader(open(H + '/results/all_pass.csv'))}; eye = json.load(open(H + '/results/eye.json')); ids = [a for a, q in A.items() if q['eye']]
    ids += [r['id'] for r in RES if r['id'] not in A and (z := S.verdict(r)) and z['ok'] and z['wok']]
    out = []
    for sid in ids:
        r = R[sid]; q = Q[sid]; v = S.verdict(r); e = r['e']
        if not os.path.exists(f'{H}/data/lc/{sid}.npz'): T.load(sid, q['ra'], q['dec'], r['P'], float(q['tp']) + T.TREF, float(q['P_e']))
        t, ph, g, m, sec, seg, F, full, tide, c = fold(r, v); ec = eclipse(ph, g, t, v); ha = harm(t, ph, g, sec, v, v['wid'], ec); a = A.get(sid, {})
        out.append(dict(id=sid, tic=r['tic'], ra=float(q['ra']), dec=float(q['dec']), G=r['G'], teff=float(q['teff']), R1=float(q['R1']), M1=float(q['M1']), m2=float(q['m2_60']), fill=float(q['fill_peri']), P=v['P'], P_gaia=r['P'], P_e=float(q['P_e']), T0=v['T0'], e=e, e_e=float(q['e_e']), w=r['w'], w_e=float(q['w_e']), K=float(q['K']), type=q['type'], S=v['S'], Sp=v['S'] * (1 - e) ** -3, Sexp=r['S_pred'], s2i=v['s2i'], wl=(r['w'] + v['dw']) % 360, dw=v['dw'], pp=float(np.ptp(tide) * 1e6), z=v['z'], npas=v['npas'], nm=v['nm'], rms=v['rms'], prov=r['prov'], ecl=ec, harm=ha, cls0=a.get('cls'), eye=eye.get(sid, a.get('eye', 'not inspected'))[:60], known_as=[a.get('vsx'), a.get('tess_eb'), a.get('dr4_eclipsing')], c25=a.get('searched_by_callahan25')))
    json.dump(out, open(P0 + '/stars.json', 'w')); pr = [o for o in out]
    for k in range(0, len(pr), 24):
        fig, ax = plt.subplots(8, 6, figsize=(17, 19)); [a.axis('off') for a in ax.flat]
        for i, o in enumerate(pr[k:k + 24]):
            sid = o['id']; r = R[sid]; v = S.verdict(r); t, ph, g, m, sec, seg, F, full, tide, c = fold(r, v); a = ax[2 * (i // 6)][i % 6]; a.axis('on'); y = (g + m) * 1e3; cm = plt.cm.tab10(np.unique(sec, return_inverse=True)[1] % 10); a.scatter(ph, y, s=1, c=cm); a.plot(F.ph, full * 1e3, 'k-', lw=.8); l, h = np.percentile(y, [.3, 99.7]); a.set_ylim(l - .15 * (h - l), h + .15 * (h - l)); [a.axvline(x[0], c='m', lw=.5) for x in o['ecl']]; a.set_title(f"{k+i} {sid} T{o['teff']:.0f}\nP{o['P']:.2f} e{o['e']:.2f} dw{o['dw']:.0f} {o['cls0']} {o['eye'][:18]}\necl {[(round(x[0],2),round(x[1])) for x in o['ecl']]}", fontsize=6); a.tick_params(labelsize=5)
            b = ax[2 * (i // 6) + 1][i % 6]; b.axis('on')
            if o['harm']: An = np.array(o['harm']['spec'][0]) * 1e6; b.bar(np.arange(4, 4 + len(An)), An, color='.4'); tp = o['harm']['top'][0]; b.set_title(f"n={tp[1]} A{tp[2]:.0f} snr{tp[0]:.0f} iso{tp[3]:.1f} coh{tp[4]:.2f}/{tp[5]} pk{o['harm']['peak'][0]}", fontsize=6); b.tick_params(labelsize=5)
        plt.tight_layout(); plt.savefig(f'{P0}/build/sheet{k // 24}.png', dpi=80); plt.close()
    ra = np.array([o['Sp'] / o['Sexp'] for o in out if o['cls0'] in 'AB' and o['eye'][:3] == 'yes']); print('RESULT stars', len(out), 'tide/expected at closest approach, clear stars', len(ra), np.round(np.percentile(ra, [5, 16, 50, 84, 95]), 3)); [os.remove(f) for f in glob.glob(P0 + '/build/sheet*.png') if int(f[-5]) * 24 >= len(pr)]
