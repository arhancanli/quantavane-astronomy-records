# Step B: own ring fits of the real data and own calibration with pure damped tones in REAL off-source noise. usage: cal.py data | sim START NSIM | score START
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from lib import *
os.makedirs(D + '/ring', exist_ok=True); STARTS = (5., 7., 10., 13.)
def getpre(n):
    z = np.load(f'{D}/pre/{n}.npz'); r = {k: (z[k] if z[k].ndim else float(z[k])) for k in z.files}; return r
def smooth(a, w, h=.03, seed=1):
    r = np.random.default_rng(seed); i = r.choice(len(a), 20000, p=w); return a[i] + r.normal(0, h, 20000)      # grid of masses -> smooth draws
def lnAf(p): return np.log(p['Mf'] ** 2 * (1 + s1(p['xf'])) / 2)
def setup(n, x, dur=.1, fs=FS):
    p = getpre(n); d = [Det(n, i, fs) for i in ('H1', 'L1')]; c0 = round((lnAf(p) - .4) / DY) * DY; r = Ring(d, p['tp'] + x * p['Mf'] * MS, c0, dur); return p, d, r
def jac(r): return (r.LA[:, None] / 2 - .5 * np.log((1 + s1(SP)) / 2)[None])                                    # flat in final mass instead of ln area
KIN = (('gauss', 0), ('loud', 0), ('amp1', 1), ('amp', 1))
def res(J): m = marg(J); q = summ(m); return q, sig(q[..., 3]), zL(J)
def noisebank(dets, r, N, rng):
    """whitened real off-source stretches, same length as the ring window, one array per detector"""
    o = []
    for d, a in zip(dets, r.t0):
        t, x = d.cut(a, a + r.dur); L = d.Li(len(t)); n = len(t); i = rng.integers(d.fs * 4, len(d.x) - d.fs * 4 - n, 3 * N); tt = d.t0 + i / d.fs; i = i[np.abs(tt) > 6][:2 * N]; w = (L @ d.x[i[:, None] + np.arange(n)[None]].T).T; ok = (w ** 2).mean(1) < 1.6; assert ok.mean() > .98; o.append(w[ok][:N].astype(np.float32))   # veto of glitches: whitened mean square above 1.6 (normal pieces 0.8 to 1.3)
    return o
def loud(r):
    """best tone on the physical grid: loudness per detector (noise part removed), index"""
    q = r.r2(r.y); s = np.where(r.vis, q[0] + q[1], 0); k = int(s.argmax()); return np.array([q[0][k], q[1][k]]), k
def simulate(p, d, r, y, sp, amp, N, rng, kinds=('gauss',), aerr=True, prew=None, bank=None):
    """N catalog members of one event: true growth y, final spin sp. amp: 'match' loudness in the ring as measured; 'twin' same height at the peak as the relativity tone, own decay; 0 none. returns {kind: (N, Y, SP)}"""
    af = lnAf(p); at = af - p['yrel']; lA = at + y; R2, _ = loud(r); rho2 = max(R2.sum() - 4, 1.); share = np.clip(p['snr'] ** 2 / (p['snr'] ** 2).sum(), .1, .9); rho = np.sqrt(rho2 * share)
    if amp == 'twin':
        f0, u0, _ = ftau(af, p['xf']); f1, u1, _ = ftau(lA, sp); t0 = r.t0 - p['tp']; k = []
        for i in (0, 1): e0 = r.tone(af, p['xf'], [(1., 0.)] * 2)[i]; n0 = None; k.append(np.exp(-t0[i] * (1 / u1 - 1 / u0)))
        g0 = [np.sqrt((r_raw(r, i, af, p['xf']) ** 2).sum()) for i in (0, 1)]; g1 = [np.sqrt((r_raw(r, i, lA, sp) ** 2).sum()) for i in (0, 1)]; rho = rho * np.array(k) * np.array(g1) / np.array(g0)
    if amp == 0: rho = rho * 0
    nb = bank or noisebank(d, r, N, rng); ph = rng.uniform(0, 2 * np.pi, (2, N)); yy = []
    for i in (0, 1):
        c = r_raw(r, i, lA, sp); s = r_raw(r, i, lA, sp, np.pi / 2); g = np.cos(ph[i])[:, None] * c + np.sin(ph[i])[:, None] * s; g *= rho[i] / np.sqrt((g ** 2).sum(1))[:, None]; yy.append(nb[i][rng.permutation(len(nb[i]))[:N]] + g)
    a = smooth(p['a40'], p['w40']); med = np.median(a); a0 = a - med + at; sh = -(rng.choice(a, N) - med) if aerr else np.zeros(N); sh = np.round(np.clip(sh, -.5, .5) / DY).astype(int); out = {}
    for kd in kinds:
        jc = kd in ('amp1', 'amp'); Lk = np.empty((N, len(Y), len(SP)), np.float32)
        for b in range(0, N, 200):
            L = r.like([v[b:b + 200] for v in yy], kd) + (jac(r) if jc else 0)
            for u in np.unique(sh[b:b + 200]):
                j = np.flatnonzero(sh[b:b + 200] == u); idx = np.clip(np.arange(len(LAW)) + u, 0, len(LAW) - 1); Lk[b + j] = plane(L[j][:, idx], r.LA, a0, np.ones(len(a0)))
        out[kd] = Lk
    return out, rho
def r_raw(r, i, lA, sp, ph=0.):
    d, a = r.dets[i], r.t0[i]; f, u, _ = ftau(lA, sp); t, _ = d.cut(a, a + r.dur); return d.Li(len(t)) @ (np.exp(-(t - a) / u) * np.cos(2 * np.pi * f * (t - a) + ph))
TRU = {'G': ('rel', 'rel', 'match'), 'N0m': (0., 0., 'match'), 'N1m': (0., .14, 'match'), 'N3m': (0., .28, 'match'), 'N7m': (0., .68, 'match'), 'N0t': (0., 0., 'twin'), 'N7t': (0., .68, 'twin'), 'noise': (0., 0., 0)}
if __name__ == '__main__':
    os.nice(10); mode = sys.argv[1]
    if mode == 'data':
        J = {}; print('START', time.ctime()); names = [n for n in N9 if os.path.exists(f'{D}/pre/{n}.npz')]
        for n in names:
            p = getpre(n); d = [Det(n, i) for i in ('H1', 'L1')]; a = smooth(p['a40'], p['w40']); msg = []
            for x in STARTS:
                r = Ring(d, p['tp'] + x * p['Mf'] * MS, round((lnAf(p) - .4) / DY) * DY); R2, k = loud(r)
                for kd, jc in KIN: L = r.like(kind=kd) + (jac(r) if jc else 0); J.setdefault((x, kd), {})[n] = plane(L, r.LA, a, np.ones(len(a)))
                if x == 10.: q, z, zl = res(J[(x, 'gauss')][n]); msg = [n, pc(q), 'shrink %.2f' % q[3], 'best tone %.0f Hz %.1f ms loudness %.1f' % (r.f[k], r.u[k] * 1e3, np.sqrt(R2.sum())), 'expected y %.2f' % p['yrel']]
            print(*msg, flush=True)
        np.savez_compressed(D + '/ring/data.npz', **{f'{x:g}_{k}_{n}': v.astype(np.float32) for (x, k), o in J.items() for n, v in o.items()})
        for (x, kd), o in J.items(): q, z, zl = res(sum(o.values())); print(f'JOINT {len(o)} start {x:g} prior {kd}:', pc(q), 'P(y<0) %.1e z_B %.2f z_L %.2f' % (q[3], z, zl), '| spin free in each: %s z %.2f' % (lambda u: (pc(u), sig(u[3])))(summ(sum(marg(v) for v in o.values()))))
        print('RESULT', len(names), time.ctime())
    if mode == 'sim':
        x = float(sys.argv[2]); N = int(sys.argv[3]); print('START', sys.argv, time.ctime(), flush=True)
        for n in N9:
            fn = f'{D}/ring/sim{x:g}_{n}.npz'
            if os.path.exists(fn): continue
            t0 = time.time(); p, d, r = setup(n, x); rng = np.random.default_rng([9, sum(map(ord, n)), int(x)]); bank = noisebank(d, r, N, rng); o = {}; m = []
            for t, (y, s, am) in TRU.items():
                y = p['yrel'] if y == 'rel' else y; s = p['xf'] if s == 'rel' else s; q, rho = simulate(p, d, r, y, s, am, N, rng, ('gauss', 'loud'), bank=bank); o[t] = q['gauss']; o[t + '_loud'] = q['loud']; m.append('%s %.1f' % (t, np.sqrt((rho ** 2).sum())))
            np.savez(fn + '.tmp.npz', **{k: v.astype(np.float16) if False else v for k, v in o.items()}); os.rename(fn + '.tmp.npz', fn); print(n, 'injected ring loudness', *m, '%.0f s' % (time.time() - t0), flush=True)
        print('RESULT files', len([f for f in os.listdir(D + '/ring') if f.startswith(f'sim{x:g}_') and 'tmp' not in f]), 'of 9', time.ctime(), flush=True)
    if mode == 'score':
        x = float(sys.argv[2]); Z = np.load(D + '/ring/data.npz'); C = 4000
        for sfx, kd in (('', 'gauss'), ('_loud', 'loud')):
            Jd = sum(Z[f'{x:g}_{kd}_{n}'].astype(float) for n in N9); q, zb, zl = res(Jd); print(f'== start {x:g} prior {kd}: measured {pc(q)} z_B {zb:.2f} z_L {zl:.2f}')
            for t in TRU:
                rng = np.random.default_rng(4); S = np.zeros((C, len(Y), len(SP)), np.float32)
                for n in N9: z = np.load(f'{D}/ring/sim{x:g}_{n}.npz')[t + sfx]; S += z[rng.integers(0, len(z), C)]
                q, b, l = res(S.astype(float)); f = lambda z, o: (np.mean(z >= o) + .5 / C)
                print('  %-5s median y %+.2f +- %.2f | z_B mean %.2f sd %.2f, above 1.64 %.3f, above 2.3 %.3f, share at or above measured %.4f = %.2f sigma | z_L mean %.2f sd %.2f, above 1.64 %.3f, share at or above measured %.4f = %.2f sigma' % (t, q[:, 1].mean(), q[:, 1].std(), b.mean(), b.std(), np.mean(b > 1.64), np.mean(b > 2.326), f(b, zb), sig(f(b, zb)), l.mean(), l.std(), np.mean(l > 1.64), f(l, zl), sig(f(l, zl))), flush=True)
