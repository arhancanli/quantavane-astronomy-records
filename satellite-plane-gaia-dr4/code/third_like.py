"""program 3, step 3: own likelihood of the share f in the plane, for every published list of the LMC family, priors on the width, bad motions, distances.
Conditional on place: L_i = E_post[ plane density at the pole / its mean along the great circle ], averaged by brute force over the circle (no Bessel function)."""
import sys, json, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from third_core import *
FF = np.linspace(0, .98, 50); SG = np.array([6, 8, 10, 12.5, 16, 20, 25, 32, 40.]); CC = np.linspace(0, 1, 11)   # share, width per axis (deg), share with +normal
KK = 1 / np.radians(SG)**2
PH = (np.arange(720) + .5) * 2 * np.pi / 720
def grid(d, rng, N=4000, n=N0, sel=None, C=None, pm=None):
    P, w, X, V = draws(d, N, rng, pm=pm, C=C); c = P @ n; x0 = pos(d, np.array([d['D']]))[0]; u, a, b = frame(x0); circ = (np.cos(PH)[:, None] * a + np.sin(PH)[:, None] * b) @ n
    A = 2 * KK / (1 - np.exp(-2 * KK))          # relative to a flat sphere
    up = np.array([(w * np.exp(k * (c - 1))).sum() for k in KK]) * A; um = np.array([(w * np.exp(k * (-c - 1))).sum() for k in KK]) * A
    z = np.array([np.exp(k * (circ - 1)).mean() for k in KK]) * A
    f = FF[:, None, None]; cc = CC[None, None]; return np.log((f * (cc * up[None, :, None] + (1 - cc) * um[None, :, None]) + 1 - f) / (f * z[None, :, None] + 1 - f))
def lse(x): m = x.max(); return m + np.log(np.exp(x - m).sum())
def summ(T, wp=None):
    """T = sum of grids; wp = prior over (f,s,c)"""
    p = np.zeros_like(T) if wp is None else np.log(np.broadcast_to(wp, T.shape) + 1e-300); p = p - lse(p); q = T + p; e = lse(q); w = np.exp(q - e); m = w.sum((1, 2)); c = np.cumsum(m); c = (c - m / 2) ; iq = lambda t: float(np.interp(t, c, FF)); return e, iq(.5), iq(.95), iq(.025), iq(.975), w
def cdf_less(ma, mb): return float(sum(ma[i] * (mb[i + 1:].sum() + .5 * mb[i]) for i in range(len(ma))))
def shared(Tf, Tc):
    """same width and sense for faint and classical, separate shares"""
    a = np.exp(Tf - Tf.max()); b = np.exp(Tc - Tc.max()); W = (a.sum(0) * b.sum(0)); mf = (a * b.sum(0)[None]).sum((1, 2)); mf /= mf.sum(); J = np.einsum('fsc,gsc->fg', a, b); J /= J.sum(); i, j = np.indices(J.shape); c = np.cumsum(mf) - mf / 2; return float(np.interp(.5, c, FF)), float(np.interp(.95, c, FF)), float(J[i < j].sum() + .5 * J[i == j].sum())
BASE = ['Carina II', 'Carina III', 'Horologium I', 'Hydrus I']
LISTS = {
 'nobody left out': [],
 'Kallivayalil 2018, Patel 2020 long-term (4)': BASE,
 'Erkal+Belokurov 2020, Patel 2020 all, the rule (6)': BASE + ['Phoenix II', 'Reticulum II'],
 '+ DELVE 2 (Cerny 2026; own orbits) (7)': BASE + ['Phoenix II', 'Reticulum II', 'DELVE 2'],
}
def main():
    rng = np.random.default_rng(31); S = [d for d in load() if d['dr4'] or d['n'] == 'Sagittarius']; G = {d['n']: grid(d, rng) for d in S}; Q = {}
    for d in S: P, w, X, V = draws(d, 8000, rng); Q[d['n']] = (float(w[P @ N0 >= COS].sum()), reach(pos(d, np.array([d['D']]))[0]), float(w[P @ N0 <= -COS].sum()))
    fa = [d['n'] for d in S if d['grp'] == 'faint']; Tc = sum(G[n] for n in CLASS)
    ex = json.load(open(B + '/data/lists_extra.json')) if os.path.exists(B + '/data/lists_extra.json') else {}
    L = dict(LISTS); L.update(ex.get('lists', {})); prob = ex.get('prob', {})
    def pb(o, p):          # exact Poisson-binomial tail, linear between integers
        q = np.array([1.]); 
        for x in p: q = np.convolve(q, [1 - x, x])
        t = np.append(q[::-1].cumsum()[::-1], 0); k = int(np.floor(o)); return t[k] if o == k else t[k] * (k + 1 - o) + t[k + 1] * (o - k)
    REC = []
    def line(nm, use, wt=None):
        T = sum(G[n] for n in use); e, md, u95, lo, hi, w = summ(T); fs, us, pl = shared(T, Tc); o = sum(Q[n][0] for n in use); ch = sum(Q[n][1] for n in use)
        REC.append(dict(name=nm, n=len(use), plus=o, chance=ch, minus=sum(Q[n][2] for n in use), lnB=float(e), f=md, lo=lo, hi=hi, f_cl=fs, lim=us, less=pl)); print('%-52s n=%2d +cone %.1f chance %.1f p=%.4f -cone %.1f | lnB %5.2f f %.2f (95%%: %.2f-%.2f) | width as classical: f %.2f <%.2f P(faint<class) %.3f' % (nm, len(use), o, ch, pb(o, [Q[n][1] for n in use]), sum(Q[n][2] for n in use), e, md, lo, hi, fs, us, pl))
    e, md, u, lo, hi, w = summ(Tc); print('classical 10: lnB %.2f f %.2f (95%%: %.2f-%.2f); width posterior median %.0f deg' % (e, md, lo, hi, np.interp(.5, np.cumsum(w.sum((0, 2))), SG)))
    print('--- lists'); 
    for nm, out in L.items(): line(nm, [n for n in fa if n not in out])
    R6 = [r for r in REC if not r['name'].startswith(('Vasiliev 2024 present members', 'own orbits'))]; json.dump(R6, open(B + '/data/lists_program3.json', 'w'), indent=0)
    for pnm, prob in (('probability from own orbits', ex.get('prob', {})), ('probability from Vasiliev 2024', ex.get('prob_vas', {}))):
        use = [n for n in fa if prob.get(n, 0) < 1]; T = sum(np.log(prob.get(n, 0) + (1 - prob.get(n, 0)) * np.exp(G[n])) for n in use); e, md, u95, lo, hi, w = summ(T); fs, us, pl = shared(T, Tc)
        W = {n: 1 - prob.get(n, 0) for n in fa}; print('%-52s sum of weights %.1f +cone %.1f chance %.1f | lnB %.2f f %.2f (%.2f-%.2f) | width as classical f %.2f <%.2f P %.3f' % (pnm, sum(W.values()), sum(W[n] * Q[n][0] for n in fa), sum(W[n] * Q[n][1] for n in fa), e, md, lo, hi, fs, us, pl))
    first34 = [n for n in fa if n not in LMC_RULE and n not in ('Bootes V', 'Draco III')]; now = [n for n in fa if n not in LMC_RULE + ['DELVE 2']]
    print('--- samples'); line('the first run\'s 34 (Bootes V and Draco III missing)', first34); line('own best: 36 minus DELVE 2', now)
    es = {d['n']: d for d in S}; sp = {}
    for d in S: P, w, X, V = draws(d, 3000, rng); m = (P * w[:, None]).sum(0); m /= np.linalg.norm(m); sp[d['n']] = float(np.degrees(np.sqrt((w * np.arccos(np.clip(P @ m, -1, 1))**2).sum())))
    good = [n for n in now if sp[n] < 15]; print('poles worse than 15 deg:', [(n, round(sp[n])) for n in now if sp[n] >= 15]); line('best without poles worse than 15 deg', good); line('best without Leo IV and Pegasus IV', [n for n in now if n not in ('Leo IV', 'Pegasus IV')]); line('best without star counts N<10', [n for n in now if n not in ('Bootes IV', 'Bootes V', 'Leo V', 'Leo VI', 'Columba I', 'Pictor I', 'Cetus II', 'DELVE 2')])
    line('best beyond 60 kpc', [n for n in now if es[n]['rg'] >= 60]); line('best nearer than 60 kpc', [n for n in now if es[n]['rg'] < 60])
    T = sum(G[n] for n in now); T34 = sum(G[n] for n in first34)
    print('--- limit against the width (95 percent upper; first run 34 | own best)'); print('  '.join('%g deg: %.2f|%.2f' % (s, summ(T34[:, i:i + 1])[2], summ(T[:, i:i + 1])[2]) for i, s in enumerate(SG)))
    for nm, wp in (('flat in f and in ln width', None), ('flat in width', (SG * np.gradient(np.log(SG)))[None, :, None]), ('f prior 1/sqrt(f(1-f))', (1 / np.sqrt((FF + .01) * (1 - FF)))[:, None, None]), ('only +normal', (CC == 1)[None, None].astype(float)), ('half and half', (abs(CC - .5) < .01)[None, None].astype(float))):
        a, b = summ(T34, wp), summ(T, wp); print('  prior %-26s first34: lnB %.2f f %.2f <%.2f | best: lnB %.2f f %.2f <%.2f' % (nm, a[0], a[1], a[2], b[0], b[1], b[2]))
    print('--- errors')
    for nm, fe, fD in (('distance errors x2', 1, 2), ('distance errors 10 percent', 1, None), ('motion errors x1.5', 1.5, 1), ('motion errors x0.7', .7, 1)):
        g = 0
        for n in now: d = dict(es[n]); d['eD'] = .1 * d['D'] if fD is None else d['eD'] * fD; d['e'] = d['e'] * fe; g = g + grid(d, rng, 3000)
        a = summ(g); s = shared(g, Tc); print('  %-28s lnB %.2f f %.2f (95%%: %.2f-%.2f), width as classical <%.2f' % (nm, a[0], a[1], a[3], a[4], s[1]))
    print('--- other normals (own best)')
    for nm, n in (('(157.3,-12.7) classical positions', nvec(157.3, -12.7)), ('(179.4,3.3) Martinez-Garcia 2026', nvec(179.4, 3.3)), ('(182,-2) Shao 2019 poles', nvec(182, -2)), ('LMC pole', None)):
        if n is None: P, w, _, _ = draws(es['LMC'], 2000, rng); n = (P * w[:, None]).sum(0); n /= np.linalg.norm(n)
        g = sum(grid(es[k], rng, 3000, n) for k in now); a = summ(g); o = 0; ch = []
        for k in now: P, w, _, _ = draws(es[k], 3000, rng); o += float(w[P @ n >= COS].sum()); ch.append(reach(pos(es[k], np.array([es[k]['D']]))[0], n))
        print('  %-36s +cone %.1f chance %.1f p=%.4f lnB %.2f f %.2f (%.2f-%.2f)' % (nm, o, sum(ch), pb(o, ch), a[0], a[1], a[3], a[4]))
    print('RESULT like', len(S))
if __name__ == '__main__': main()
