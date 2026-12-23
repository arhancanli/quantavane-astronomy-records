"""program 3, step 4: has the DR3 -> DR4 step any power? 1000 artificial sets for chance and for a plane (f drawn from the DR3 posterior, and f fixed)."""
import sys, csv, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from third_core import *
import third_like as R
from third_key import key
rng = np.random.default_rng(77); NS = int(sys.argv[1]); SYS = .023
DR3 = {d['key']: d for d in json.load(open(B + '/data/sample_dr3.json'))}; S = [d for d in load() if d['dr4'] or d['n'] == 'Sagittarius']; U = []
for d in S:      # published DR3 motion of the repaired sample, error plus 0.023 mas/yr
    r = DR3[key(d['n'], DR3)]; d['m3'], d['C3'] = np.array([r['pmra'], r['pmdec']]), cov((r['epmra'], r['epmdec']), r['rho'], SYS); d['C4'] = cov(d['e'], d['rho']); U.append(d)
class Fast:
    """grid as in third_like for many simulated motions at once"""
    def __init__(s, d, N, rng):
        s.d = d; D = np.abs(rng.normal(d['D'], d['eD'], N)); s.D = D; r, e, n = base(d); s.r, s.e, s.n = r, e, n; X = pos(d, D); s.X = X; s.u = X / np.linalg.norm(X, axis=1)[:, None]; s.v = rng.normal(d['v'], d['ev'], N); s.z = rng.normal(0, 1, (N, 2))
        x0 = pos(d, np.array([d['D']]))[0]; u, a, b = frame(x0); circ = (np.cos(R.PH)[:, None] * a + np.sin(R.PH)[:, None] * b) @ N0; s.A = 2 * R.KK / (1 - np.exp(-2 * R.KK)); s.zz = np.array([np.exp(k * (circ - 1)).mean() for k in R.KK]) * s.A
    def cos(s, m, C):
        """m (q,2) -> cos angle and weights (q,N)"""
        p = m[:, None] + s.z @ np.linalg.cholesky(C).T; V = s.v[None, :, None] * s.r + K * s.D[None, :, None] * (p[..., :1] * s.e + p[..., 1:] * s.n) + SUN; L = np.cross(s.X[None], V); l = np.linalg.norm(L, axis=-1); w = np.exp(-(l / np.linalg.norm(s.X, axis=1))**2 / 2 / ST**2) + 1e-300; return (L @ N0) / l, w / w.sum(1, keepdims=True)
    def G(s, m, C):
        c, w = s.cos(m, C); up = np.stack([(w * np.exp(k * (c - 1))).sum(1) for k in R.KK], 1) * s.A; um = np.stack([(w * np.exp(k * (-c - 1))).sum(1) for k in R.KK], 1) * s.A
        f = R.FF[None, :, None, None]; cc = R.CC[None, None, None]; return np.log((f * (cc * up[:, None, :, None] + (1 - cc) * um[:, None, :, None]) + 1 - f) / (f * s.zz[None, None, :, None] + 1 - f)), (w * (c >= COS)).sum(1), np.degrees((w * np.arccos(np.clip(c, -1, 1))).sum(1))
def one(names, tag):
    L = [d for d in U if d['n'] in names]; Tc = sum(Fast(d, 3000, rng).G(d['m3'][None], d['C3'])[0][0] for d in U if d['n'] in CLASS); FS = [Fast(d, 1400, rng) for d in L]
    g3 = [f.G(d['m3'][None], d['C3']) for f, d in zip(FS, L)]; g4 = [f.G(d['pm'][None], d['C4']) for f, d in zip(FS, L)]; W = Tc + sum(g[0][0] for g in g3); W = W - R.lse(W); w3 = np.exp(W).ravel()
    M = R.lse(W + sum(b[0][0] - a[0][0] for a, b in zip(g3, g4))); dn = sum(b[1][0] - a[1][0] for a, b in zip(g3, g4)); room = [i for i, (a, b) in enumerate(zip(g3, g4)) if a[1][0] > .25 and a[1][0] < .98]; da = np.mean([g4[i][2][0] - g3[i][2][0] for i in room]) if room else np.nan
    out = {}
    for mod in ('chance', 'plane DR3 posterior', 'plane f=0.3', 'plane f=0.6'):
        TT = np.zeros((NS,) + W.shape, dtype=np.float32); DN = np.zeros(NS); DA = np.zeros(NS); ix = np.unravel_index(rng.choice(w3.size, NS, p=w3 / w3.sum()), W.shape); fv = R.FF[ix[0]] if 'post' in mod else np.full(NS, float(mod[-3:]) if 'f=' in mod else 0.); si = ix[1] if 'post' in mod else np.full(NS, 4); cv = R.CC[ix[2]] if 'post' in mod else np.full(NS, .75)
        for i, (f, d) in enumerate(zip(FS, L)):
            p = rng.multivariate_normal(d['m3'], d['C3'], 5000); k0 = rng.integers(0, 1400, 5000); V = f.v[k0][:, None] * f.r + K * f.D[k0][:, None] * (p[:, :1] * f.e + p[:, 1:] * f.n) + SUN; Lz = np.cross(f.X[k0], V); l = np.linalg.norm(Lz, axis=1); c = (Lz @ N0) / l; w = np.exp(-(l / np.linalg.norm(f.X[k0], axis=1))**2 / 2 / ST**2) + 1e-300
            dens = np.stack([(A * np.exp(k * (c - 1)), A * np.exp(k * (-c - 1))) for k, A in zip(R.KK, f.A)]); t = np.zeros((NS, 2)); cw0 = np.cumsum(w); 
            for q in range(NS):
                cw = cw0 if fv[q] == 0 else np.cumsum(w * (fv[q] * (cv[q] * dens[si[q], 0] + (1 - cv[q]) * dens[si[q], 1]) + 1 - fv[q])); t[q] = p[min(np.searchsorted(cw, rng.random() * cw[-1]), 4999)]
            C3, C4 = d['C3'], d['C4']; ev = np.linalg.eigvalsh(np.linalg.solve(C3, C4)).max(); C4 = C4 * min(1, .98 / ev); Ki = C4 @ np.linalg.inv(C3); m4 = t + (d['m3'] - t) @ Ki.T + rng.multivariate_normal([0, 0], C4 - Ki @ C4, NS, check_valid='ignore')
            for a in range(0, NS, 100): g, n_, an = f.G(m4[a:a + 100], C4); TT[a:a + 100] += g - g3[i][0]; DN[a:a + 100] += n_ - g3[i][1][0]; DA[a:a + 100] += (an - g3[i][2][0]) / max(len(room), 1) if i in room else 0
        out[mod] = np.array([R.lse(W + x) for x in TT]), DN, DA
    ch = out['chance']; print('%s: n=%d room %d | observed M %.2f, change of count %.2f, mean angle change %.1f deg' % (tag, len(L), len(room), M, dn, da)); hi = np.percentile(ch[0], 95), np.percentile(ch[1], 95), np.percentile(ch[2], 5)
    print('  chance: M %.2f (16-84 %.2f..%.2f) share>=obs %.3f | count share>=obs %.3f | angle share<=obs %.3f' % (*np.percentile(ch[0], [50, 16, 84]), (ch[0] >= M).mean(), (ch[1] >= dn).mean(), (ch[2] <= da).mean()))
    for mod in list(out)[1:]:
        o = out[mod]; print('  %-20s M %.2f (16-84 %.2f..%.2f) share<=obs %.3f | power at 5 percent false alarm: M %.2f, count %.2f, angle %.2f | AWAY power (chance below its 5 percent point) %.2f' % (mod, *np.percentile(o[0], [50, 16, 84]), (o[0] <= M).mean(), (o[0] > hi[0]).mean(), (o[1] > hi[1]).mean(), (o[2] < hi[2]).mean(), (ch[0] < np.percentile(o[0], 5)).mean()))
    print('RESULT step', tag, len(out), NS, flush=True)
fa = [d['n'] for d in U if d['grp'] == 'faint' and d['n'] not in LMC_RULE]; print(len(U), 'galaxies,', len(fa), 'faint of the rule')
V3 = ('Bootes V', 'Leo IV', 'Pegasus IV')
for tag, no in (('rule', ()), ('without DELVE 2', ('DELVE 2',)), ('without Bootes V', V3[:1]), ('without Leo IV, Pegasus IV', V3[1:]), ('without the three', V3), ('first run', ('Bootes V', 'Draco III'))): one([n for n in fa if n not in no], tag)
