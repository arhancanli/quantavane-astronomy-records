# Step A: own relativity fit (peak times, mass) and own pre-merger masses and spins on a grid. usage: before.py NAME ... ; one file per event, resumable
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from lib import *
B = dict(np.load(D + '/bank.npz')); XG = B['x']; FP = 1024
_c = np.linspace(-.999, .999, 1999); _p = -np.log(np.abs(_c) + 1e-4); _p /= _p.sum(); _m = np.convolve(_p, _p); _mx = np.linspace(-.999, .999, len(_m)); lpc = lambda c: np.interp(c, _mx, np.log(_m / _m.max() + 1e-12))   # chi_eff-like prior for two isotropic spins, flat magnitudes
Q2 = np.array([1., .82, .67, .54, .44, .36]); C2 = np.round(np.arange(-.6, .76, .15), 3)
def bank_at(q, c):
    """bilinear in (eta, chi) of log amplitude and phase"""
    e = B['q'] / (1 + B['q']) ** 2; x = q / (1 + q) ** 2; i = int(np.clip(np.searchsorted(-e, -x) - 1, 0, len(e) - 2)); u = (x - e[i]) / (e[i + 1] - e[i]); j = int(np.clip(np.floor((c + .7) / .1 + 1e-9), 0, len(B['c']) - 2)); v = (c - B['c'][j]) / .1
    f = lambda T: (1 - u) * ((1 - v) * T[i, j] + v * T[i, j + 1]) + u * ((1 - v) * T[i + 1, j] + v * T[i + 1, j + 1]); return f(B['A']), f(B['P'])
def scan(dets, seg, Ms, qs, cs, tgrid):
    """ln marginal likelihood summed over arrival time per detector: (len(Ms), len(qs), len(cs)), and best times, loudness"""
    out = np.zeros((len(Ms), len(qs), len(cs))); bt = np.zeros((len(dets),) + out.shape); r2b = np.zeros_like(bt); W = []
    for d, (a, b) in zip(dets, seg): t, x = d.cut(a, b); L = d.Li(len(t)).astype(np.float32); W.append((t, (L @ x).astype(np.float32), L))
    for iq, q in enumerate(qs):
        for ic, c in enumerate(cs):
            lA, ph = bank_at(q, c)
            for iM, M in enumerate(Ms):
                for k, (t, y, L) in enumerate(W):
                    x = (t[:, None] - tgrid[k][None]) / (M * MS); a = np.exp(np.interp(x.ravel(), XG, lA, left=-30, right=-30)); p = np.interp(x.ravel(), XG, ph); X = L @ (a * np.cos(p)).reshape(x.shape).astype(np.float32); Z = L @ (a * np.sin(p)).reshape(x.shape).astype(np.float32)
                    r2, ld = quad(y, X, Z); l = lnB(r2, ld, 'amp1'); m = l.max(); out[iM, iq, ic] += m + np.log(np.exp(l - m).mean()); i = int(r2.argmax()); bt[k, iM, iq, ic] = tgrid[k][i]; r2b[k, iM, iq, ic] = r2[i]
    return out, bt, r2b
def lnA0_grid(Ms, qs, cs):
    M, q, c = np.meshgrid(Ms, qs, cs, indexing='ij'); m1 = M / (1 + q); m2 = M - m1; return np.log((m1 ** 2 + m2 ** 2) * (1 + s1(c)) / 2), np.log(M) - 2 * np.log1p(q) + lpc(c)      # flat in m1, m2: dm1 dm2 = M/(1+q)^2 dM dq
def seob_final(q, c):
    """final mass fraction and spin of the waveform itself, from lalsimulation if present, else a fit by Barausse and Rezzolla 2009 / 2012 (equal aligned spins)"""
    e = q / (1 + q) ** 2; a = (c + c * q * q) / (1 + q * q); af = c + e * c * (-.1229 * c + .4537 * e - 2.8904) + e * (2 * np.sqrt(3) - 3.5171 * e + 2.5763 * e * e) if False else None
    z = a; af = z + (-.1229) * z * z * e + .4537 * z * e * e + (-2.8904) * z * e + 2 * np.sqrt(3) * e - 3.5171 * e * e + 2.5763 * e ** 3
    Z1 = 1 + (1 - z * z) ** (1 / 3) * ((1 + z) ** (1 / 3) + (1 - z) ** (1 / 3)); Z2 = np.sqrt(3 * z * z + Z1 * Z1); r = 3 + Z2 - np.sign(z) * np.sqrt((3 - Z1) * (3 + Z1 + 2 * Z2)); Ei = np.sqrt(1 - 2 / (3 * r)); return 1 - ((1 - Ei) * e + 4 * e * e * (4 * .04827 + 16 * .01707 * z * (z + 1) + Ei - 1)), af
if __name__ == '__main__':
    os.nice(10); os.makedirs(D + '/pre', exist_ok=True)
    for n in sys.argv[1:]:
        fn = f'{D}/pre/{n}.npz'
        if os.path.exists(fn): continue
        t0 = time.time(); g = TG[n]; dets = [Det(n, i, FP) for i in ('H1', 'L1')]; Mt = (g['m1'] + g['m2']) * (1 + g['z']) if not n.startswith('GW150914') else 71.
        # relativity fit to everything: coarse in time then fine
        T0 = np.arange(-.06, .0601, .001); Ms = Mt * np.exp(np.arange(-.3, .31, .05)); qs = [1., .7, .45]; cs = [-.3, 0., .3]; o, bt, r = scan(dets, [(-1., .15)] * 2, Ms, qs, cs, [T0, T0]); b = np.unravel_index(o.argmax(), o.shape); tb = [bt[k][b] for k in (0, 1)]
        Ms = Ms[b[0]] * np.exp(np.arange(-.12, .121, .02)); qs = [1., .85, .7, .57, .45]; cs = np.arange(-.4, .61, .1); T = [x + np.arange(-.004, .00401, .00025) for x in tb]; o, bt, r = scan(dets, [(-1., .15)] * 2, Ms, qs, cs, T); a0, lp = lnA0_grid(Ms, qs, cs); w = np.exp(o + lp - (o + lp).max()); w /= w.sum(); b = np.unravel_index((o + lp).argmax(), o.shape)
        tp = np.array([(w * bt[k]).sum() for k in (0, 1)]); tsd = np.array([np.sqrt((w * (bt[k] - tp[k]) ** 2).sum()) for k in (0, 1)]); Mg, qg, cg = np.meshgrid(Ms, qs, cs, indexing='ij'); ef, af = seob_final(qg, cg); Mfit = float((w * Mg).sum()); Mf = float((w * Mg * ef).sum()); xf = float((w * af).sum()); yg = np.log((Mg * ef) ** 2 * (1 + s1(af)) / 2) - a0
        res = dict(tp=tp, tsd=tsd, M=Mfit, Mf=Mf, xf=xf, snr=np.sqrt(r[:, b[0], b[1], b[2]]), yrel=float((w * yg).sum())); msg = 'fit: peak H1 %.4f L1 %.4f (+- %.1f %.1f ms) M %.1f Mf %.1f af %.2f loudness %.1f %.1f y expected %.2f |' % (*tp, *(1e3 * tsd), Mfit, Mf, xf, *res['snr'], res['yrel'])
        for cut in (40., 0.):
            Ms = Mfit * np.exp(np.arange(-.3, .42, .02) if (res['snr'] ** 2).sum() > 500 else np.arange(-.6, 1.01, .06)); e = [x - cut * Mfit * MS for x in tp]; T = [x + np.arange(-.03, .0301, .001) for x in tp]; o, bt, r = scan(dets, [(x - 1.1, x) for x in e], Ms, Q2, C2, T); a0, lp = lnA0_grid(Ms, Q2, C2); dq = np.gradient(Q2)[None, :, None]; w = np.exp(o + lp - (o + lp).max()) * np.abs(dq); w /= w.sum(); s = np.argsort(a0.ravel()); cw = np.cumsum(w.ravel()[s]); q = np.interp([.05, .16, .5, .84, .95], cw, a0.ravel()[s]); b = o.argmax(); res[f'a{cut:g}'] = a0.ravel(); res[f'w{cut:g}'] = w.ravel(); res[f'q{cut:g}'] = q; res[f'snr{cut:g}'] = np.sqrt(sum(r[k].ravel()[b] for k in (0, 1))); msg += ' cut %g: area before %.0f [%.0f, %.0f] loudness %.1f' % (cut, *np.exp(q[[2, 0, 4]]), res[f'snr{cut:g}'])
        np.savez(fn + '.tmp.npz', **res); os.rename(fn + '.tmp.npz', fn); print(n, msg, '%.0f s' % (time.time() - t0), flush=True)
    print('RESULT files', len([f for f in os.listdir(D + '/pre') if 'tmp' not in f]), time.ctime(), flush=True)
