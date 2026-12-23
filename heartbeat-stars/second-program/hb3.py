"""THIRD PASS: hb2.py with one repair: the search for fast sinusoids stops below the sampling limit (30-minute sectors).
SECOND PASS (after the frozen run was seen on 23 stars): identical to hb.py except the eclipse step (function dips) and extra display curves.
Heartbeat test, written from scratch. Trend, star variability and pulse are fitted TOGETHER: the trend/variability is a Gaussian process (covariance), the pulse is the
equilibrium-tide shape dF = S (a/r)^3 (1 - 3 sin^2 i sin^2(nu+w)) with S>=0, 0<=sin^2 i<=1 (w = argument of periastron in the radial-velocity sense, so conjunctions sit at nu+w = 90, 270 deg:
the star is seen end-on there and is faintest), plus a Doppler-boosting term cos(nu+w) with a 400 ppm prior. No detrended curve is ever made for the test, so a wide pulse is not eaten; it only costs sensitivity."""
import json, numpy as np
from scipy.linalg import cho_factor, cho_solve, solve_triangular, cholesky; from scipy.optimize import minimize
T0 = 936.875; NG = 8192; WG = np.arange(0, 180, 10.); D2R = np.pi / 180
def table(e):
    M = 2 * np.pi * ((np.arange(NG) + .5) / NG - .5); E = M + e * np.sin(M)
    for _ in range(60): E -= (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    c = (np.cos(E) - e) / (1 - e * np.cos(E)); s = np.sqrt(1 - e * e) * np.sin(E) / (1 - e * np.cos(E)); h = (1 - e * np.cos(E)) ** -3.
    return np.stack([h, h * (c * c - s * s), h * 2 * s * c, c, s], 1)
def width(e):
    h = table(e)[:, 0]; return np.mean(h > (h.max() + h.min()) / 2)
def shape(tab, c, w):               # tidal model on the phase grid, c = (alpha, beta), w in deg
    return c[0] * tab[:, 0] + c[1] * (tab[:, 1] * np.cos(2 * w * D2R) - tab[:, 2] * np.sin(2 * w * D2R) - tab[:, 0] / 3)
def tidal(tab, S, s2, w): return S * tab[:, 0] * (1 - 1.5 * s2) + 1.5 * S * s2 * (tab[:, 1] * np.cos(2 * w * D2R) - tab[:, 2] * np.sin(2 * w * D2R))
def look(ph): return (((ph + .5) % 1) * NG).astype(int) % NG
def read(fn, kind):
    z = np.load(fn); m = json.loads(str(z['meta'])); X = []
    for u in m['used']:
        if f't{u[0]}' in z.files: X.append([u[0], z[f't{u[0]}'], (z[f'{kind}{u[0]}'] - 1) * 1e6])
    return X, m
def segments(X):                    # -> list of (sector, t, y) on 10-minute bins: split at gaps, trim ends, drop lone outliers
    out = []
    for s, t, y in X:
        g = np.isfinite(y); t, y = t[g], y[g]
        if len(t) < 50: continue
        k = np.r_[0, np.nonzero(np.diff(t) > .6)[0] + 1, len(t)]
        for a, b in zip(k[:-1], k[1:]):
            tt, yy = t[a:b], y[a:b]; g = (tt > tt[0] + .25) & (tt < tt[-1] - .2); tt, yy = tt[g], yy[g]
            if len(tt) < 60 or tt[-1] - tt[0] < 2: continue
            p = np.pad(yy, 3, mode='edge'); med = np.median(np.stack([p[j:len(yy) + j] for j in range(7)]), 0); r = yy - med; g = np.abs(r) < 6 * 1.4826 * np.median(np.abs(r)) + 1e-9; out.append((s, tt[g], yy[g]))
    return out
def rebin(t, y, dt):
    b = np.floor(t / dt); k = np.r_[0, np.nonzero(np.diff(b))[0] + 1]; m = np.diff(np.r_[k, len(t)]); c = np.add.reduceat(y, k) / m; g = m >= .4 * np.median(m); return (b[k][g] + .5) * dt, c[g]
def prewhiten(S, flo, mask, nmax=20):   # remove steady sinusoids faster than flo, sector by sector; returns new list and count
    new = []; cnt = 0
    for sec in sorted({s[0] for s in S}):
        Q = [s for s in S if s[0] == sec]; t = np.concatenate([s[1] for s in Q]); y = np.concatenate([s[2] for s in Q]); lab = np.repeat(np.arange(len(Q)), [len(s[1]) for s in Q])
        i = np.floor(t * 144).astype(int); i -= i[0]; N = i[-1] + 1; h = 144 / flo; k = np.exp(-.5 * (np.arange(-int(1.5 * h), int(1.5 * h) + 1) / (h * .45)) ** 2); nf = 2 ** int(np.ceil(np.log2(N * 4))); w0 = (~mask(t)).astype(float)
        G = np.zeros(N); Wt = np.zeros(N); G[i] = y * w0; Wt[i] = w0; sm = np.convolve(G, k, 'same') / np.maximum(np.convolve(Wt, k, 'same'), 1e-3); r = (y - sm[i]) * w0; model = np.zeros(len(t)); f = np.fft.rfftfreq(nf, 1 / 144.); lim = 1.4826 * np.median(np.abs(r[w0 > 0])) * 30; r = np.clip(r, -lim, lim)
        for _ in range(nmax):
            g = np.zeros(nf); g[i] = r; A = np.abs(np.fft.rfft(g)) * 2 / max(w0.sum(), 1); q = (f > flo) & (f < min(70, .45 / np.median(np.diff(t)))); j = np.nonzero(q)[0][np.argmax(A[q])]; loc = q & (np.abs(f - f[j]) < 2.5)
            if A[j] < 5 * np.median(A[loc]): break
            best = None
            for ff in f[j] + np.linspace(-1, 1, 9) * f[1]:
                B = np.stack([np.cos(2 * np.pi * ff * t), np.sin(2 * np.pi * ff * t)], 1) ; c = np.linalg.lstsq(B * w0[:, None], r * w0, rcond=None)[0]; m = B @ c; z = np.sum(((r - m) * w0) ** 2)
                if best is None or z < best[0]: best = (z, m)
            r = (r - best[1]) * w0; model += best[1]; cnt += 1
        new += [(sec, Q[j][1], Q[j][2] - model[lab == j]) for j in range(len(Q))]
    return new, cnt
def kern(d, p):                     # p = log A1, tau1, A2, tau2, B, f, tauq  (ppm, days)
    A1, t1, A2, t2, B, f, tq = np.exp(p); x = np.sqrt(3) * d / t1; K = A1 ** 2 * (1 + x) * np.exp(-x) + A2 ** 2 * np.exp(-d / t2)
    if B > 1e-3: K = K + B ** 2 * np.exp(-d / tq) * np.cos(2 * np.pi * f * d)
    return K
LO = np.log([1, 1., 1, .04, 1e-4, .15, 1.5]); HI = np.log([3e5, 30, 3e5, 1., 1e5, 4., 30])
class Noise:
    def __init__(s, seg, dt):       # seg: list of (sector, t, y)
        s.seg = seg; s.dt = dt; s.lag = []
        for _, t, _ in seg: i = np.round((t - t[0]) / dt).astype(np.int32); s.lag.append(np.abs(i[:, None] - i[None]))
        s.sig = [max(1.4826 * np.median(np.abs(np.diff(y))) / np.sqrt(2), 3.) for _, _, y in seg]
        lens = np.array([len(t) for _, t, _ in seg]); s.sub = list(np.argsort(-lens)[:4])
    def cov(s, k, p): return kern(np.arange(s.lag[k].max() + 1) * s.dt, p)[s.lag[k]]
    def nll(s, th, X):
        q = np.exp(th[0]); p = np.clip(th[1:], LO, HI); pen = np.sum((th[1:] - p) ** 2) * 50; L = 0; F = 0; b = 0
        for k in s.sub:
            _, t, y = s.seg[k]; K = s.cov(k, p); K[np.diag_indices(len(t))] += (q * s.sig[k]) ** 2 + 1e-3
            try: c = cholesky(K, lower=True, check_finite=False)
            except Exception: return 1e12
            H = np.stack([np.ones(len(t)), (t - t.mean()) / 7], 1) * 1.; W = solve_triangular(c, np.c_[y, H, X[k]], lower=True, check_finite=False); Q, R = np.linalg.qr(W[:, 1:3]); W = W - Q @ (Q.T @ W); L += np.sum(np.log(np.diag(c))) + np.sum(np.log(np.abs(np.diag(R)))) + .5 * W[:, 0] @ W[:, 0]; F = F + W[:, 3:].T @ W[:, 3:]; b = b + W[:, 3:].T @ W[:, 0]
        if np.ndim(F) and F.shape[0]: F = F + np.eye(len(F)) * 1e-8; L -= .5 * b @ np.linalg.solve(F, b)
        return L + pen
    def fit(s, X, f0=None):
        sd = np.median([1.4826 * np.median(np.abs(y - np.median(y))) for _, _, y in s.seg]) + 5
        x0 = np.r_[.05, np.log([sd, 4., max(sd * .3, 3), .3])]; full = lambda x: np.r_[x[:5], (x[5:] if len(x) > 5 else np.log([1e-4, 1., 5.]))]
        r = minimize(lambda x: s.nll(full(x), X), x0, method='L-BFGS-B', options=dict(maxfun=110, eps=2e-2)); x, v = r.x, r.fun
        if f0 is not None:
            r2 = minimize(lambda z: s.nll(full(z), X), np.r_[x[:1], x[1] - .5, x[2], x[3] - .5, x[4], np.log([sd, f0, 6.])], method='L-BFGS-B', options=dict(maxfun=170, eps=2e-2))
            if r2.fun < v - 8: x, v = r2.x, r2.fun
        s.th = full(x); s.build()
    def build(s):
        q = np.exp(s.th[0]); p = np.clip(s.th[1:], LO, HI); s.C = []; s.v = []
        for k, (_, t, y) in enumerate(s.seg):
            K = s.cov(k, p); K[np.diag_indices(len(t))] += (q * s.sig[k]) ** 2 + 1e-3; Ki = np.linalg.inv(K); H = np.stack([np.ones(len(t)), (t - t.mean()) / 7], 1); KH = Ki @ H; C = Ki - KH @ np.linalg.solve(H.T @ KH, KH.T); s.C.append(C.astype('f4')); s.v.append(C @ y)
    def trend(s, sub, slow=True):   # GP mean of the slow part + line, given the data minus sub
        p = np.clip(s.th[1:], LO, HI).copy(); out = []
        ps = p.copy(); ps[2] = np.log(1e-3); ps[4] = np.log(1e-4) if slow else ps[4]
        for k, (_, t, y) in enumerate(s.seg):
            C = s.C[k].astype(float); r = y - sub[k]; m = s.cov(k, ps) @ (C @ r); z = r - m; H = np.stack([np.ones(len(t)), t - t.mean()], 1); K = s.cov(k, p); K[np.diag_indices(len(t))] += (np.exp(s.th[0]) * s.sig[k]) ** 2; Ki = np.linalg.solve(K, H); b = np.linalg.solve(H.T @ Ki, Ki.T @ r); out.append(m + H @ b)
        return out
def beam(w): return np.array([np.cos(w * D2R), -np.sin(w * D2R)])
def gram(N, tab4, tm, per, phis, v2=None):   # normal equations of [h0, hc, hs, beam] for every trial phase; v2 = the same for the data with the best pulse taken out
    J = len(phis); G = np.zeros((J, 4, 4)); b = np.zeros((J, 4)); Gs = []; br = np.zeros((J, 4))
    for k, (_, t, _) in enumerate(N.seg):
        X = tab4[look(((t - tm) / per)[:, None] - phis[None])]; n = len(t); Z = (N.C[k] @ X.reshape(n, -1)).reshape(n, J, 4); g = np.einsum('njk,njl->jkl', X, Z, optimize=False).astype(float); bb = np.einsum('njk,n->jk', X, N.v[k].astype('f4')).astype(float); G += g; b += bb; Gs.append((g, bb))
        if v2 is not None: br += np.einsum('njk,n->jk', X, v2[k].astype('f4'))
    return (G, b, Gs) if v2 is None else (G, b, br)
def boost(G, b): return (b[:, 3] ** 2 / (G[:, 3, 3] + 1 / 400. ** 2))[:, None]   # improvement by the boosting term alone, added when phases are compared
def solve(G, b, W):                 # constrained fit for every phase (J) and every orientation in W; returns T, alpha, beta [J, len(W)]
    q = G[:, 3, 3] + 1 / 400. ** 2; g = G[:, :3, 3]; A3 = G[:, :3, :3] - g[:, :, None] * g[:, None, :] / q[:, None, None]; b3 = b[:, :3] - g * (b[:, 3] / q)[:, None]
    U = np.zeros((len(W), 3, 2)); U[:, 0, 0] = 1; U[:, 0, 1] = -1 / 3; U[:, 1, 1] = np.cos(2 * W * D2R); U[:, 2, 1] = -np.sin(2 * W * D2R)
    A = np.einsum('wki,jkl,wlm->jwim', U, A3, U); B = np.einsum('wki,jk->jwi', U, b3); a, c, d = A[..., 0, 0], A[..., 0, 1], A[..., 1, 1]; det = np.maximum(a * d - c * c, 1e-12 * a * d + 1e-30)
    x = (d * B[..., 0] - c * B[..., 1]) / det; y = (a * B[..., 1] - c * B[..., 0]) / det; T = x * B[..., 0] + y * B[..., 1]; ok = (x >= 0) & (y >= 0); x1 = np.maximum(B[..., 0], 0) / a; y1 = np.maximum(B[..., 1], 0) / d; T1 = x1 * np.maximum(B[..., 0], 0); T2 = y1 * np.maximum(B[..., 1], 0); u = T1 >= T2
    return np.where(ok, T, np.maximum(T1, T2)), np.where(ok, x, np.where(u, x1, 0)), np.where(ok, y, np.where(u, 0, y1))
def design(seg, tab, tm, per, ph, w): 
    B = np.c_[tab[:, :3], tab[:, 3:5] @ beam(w)]; return [B[look((t - tm) / per - ph)] for _, t, _ in seg]
def ltd(phase, y, cyc, P, W):       # narrow dips that repeat: eclipses. returns (centre phase, width in phase, depth, snr) or None
    o = np.argsort(phase); x, r, c = phase[o], y[o], cyc[o]; x3 = np.r_[x - 1, x, x + 1]; cs = np.r_[0, np.cumsum(np.r_[r, r, r])]; best = None
    for w in np.array([.06, .1, .16, .25, .4]):
        w = w / P
        if w > max(.4 * W, .06 / P) or w > .12: continue
        ce = np.arange(-.5, .5, w / 4); a, b = np.searchsorted(x3, ce - w / 2), np.searchsorted(x3, ce + w / 2); n = b - a; g = n >= 4
        if g.sum() < 20: continue
        m = np.where(g, (cs[b] - cs[a]) / np.maximum(n, 1), 0.); s = 1.4826 * np.median(np.abs(m[g] - np.median(m[g]))) + 1; j = int(np.argmin(m)); dep = -m[j]; far = np.abs((ce - ce[j] + .5) % 1 - .5) > 1.5 * w; up = max(m[far].max(), 1.); k = np.r_[c, c, c][a[j]:b[j]]; rr = np.r_[r, r, r][a[j]:b[j]]; cm = np.array([rr[k == q].mean() for q in np.unique(k)])
        if dep / s > 7 and dep > 200 and dep > 2.5 * up and len(cm) >= 2 and np.mean(cm < -.3 * dep) > .7 and (best is None or dep / s > best[3]): best = (ce[j], w, dep, dep / s)
    return best
def dips(N, P, tm, v):              # best narrow bell-shaped dip (sigma up to 0.2 d) at any phase: (T, phase, sigma in days, depth, share of data stretches that show it)
    best = (0, 0, 0, 0, 0)
    for sg in (.03, .05, .08, .13, .2):
        if sg > max(.04 * P, .05): continue
        cs = np.arange(-.5, .5, sg / P / 2); G = 0; b = 0; K = []
        for k, (_, t, _) in enumerate(N.seg): x = (((t - tm) / P)[:, None] - cs + .5) % 1 - .5; B = np.exp(-.5 * (x * P / sg) ** 2).astype('f4'); g = np.sum(B * (N.C[k] @ B), 0).astype(float); q = B.T.astype(float) @ v[k]; G = G + g; b = b + q; K.append((g, q))
        T = np.where((b < 0) & (G > 0), b * b / np.maximum(G, 1e-30), 0); j = int(np.argmax(T))
        if T[j] > best[0]: d = -b[j] / G[j]; ok = [-q[j] / g[j] > .3 * d for g, q in K if g[j] > .05 * G[j]]; best = (float(T[j]), float(cs[j]), sg, float(d), float(np.mean(ok)) if len(ok) > 1 else 0.)
    return best
def analyse(X, o, nper=100, seed=1, full=False):
    """X: sectors from read(); o: dict P,P_e,e,tp,tp_e,w,w_e. One flux kind. Returns a dict of numbers (and curves when full)."""
    P, e, w = o['P'], o['e'], o['w']; tab = table(e); W = width(e); tab4 = np.c_[tab[:, :3], tab[:, 3:5] @ beam(w)].astype('f4'); S0 = segments(X); r = dict(nseg=len(S0), W=W)
    if not S0 or sum(len(s[1]) for s in S0) < 200: r['fail'] = 'too little data'; return r
    dt = float(np.clip(W * P / 15, 1 / 48, 1 / 24)); allt = np.concatenate([s[1] for s in S0]); tpb = T0 + o['tp']; nm = np.round((np.median(allt) - tpb) / P); tm = tpb + nm * P; st = np.hypot(o['tp_e'], nm * o['P_e']); ne = np.array([allt.min() - tm, allt.max() - tm]) / P
    r['sig_t'] = st; tol = float(min(.15, 3 * st / P + .2 * W)); r['tol'] = tol; step = max(.1 * W, 1 / 600); phis = np.arange(0, 1, 1 / np.ceil(1 / step)); phis = (phis + .5) % 1 - .5; phis = np.sort(phis - phis[np.argmin(np.abs(phis))])
    drift = 2 * 2.5 * o['P_e'] * np.abs(ne).max() / P; Kp = int(np.clip(np.ceil(drift / (.35 * W)), 1, 9)) | 1; dP = np.linspace(-2.5, 2.5, Kp) * o['P_e'] if Kp > 1 else np.zeros(1); r['Kp'] = Kp
    ecl = []; mask = lambda t: np.any([np.abs((((t - tm) / P - c + .5) % 1) - .5) < h for c, h, *_ in ecl] + [np.zeros(len(t), bool)], 0)
    def make(S):
        q = []
        for s, t, y in S:
            g = ~mask(t)
            if g.sum() < 40: continue
            a, b = rebin(t[g], y[g], dt)
            if len(a) > 30: q.append((s, a, b))
        return q
    def scan(N, per): G, b, Gs = gram(N, tab4, tm, per, phis); return solve(G, b, WG), G, b, Gs
    N = Noise(make(S0), dt); N.fit([np.zeros((len(t), 0)) for _, t, _ in N.seg])
    for it in range(6):             # look for eclipses, mask them, refit
        (T, al, be), G, b, _ = scan(N, P); j, i = np.unravel_index(np.argmax(T + boost(G, b)), T.shape); mod = shape(tab, (al[j, i], be[j, i]), WG[i]); pm = [mod[look((t - tm) / P - phis[j])] for _, t, _ in N.seg]; tr = N.trend(pm); t = np.concatenate([s[1] for s in N.seg]); res = np.concatenate([s[2] - a - b for s, a, b in zip(N.seg, pm, tr)]); ph = ((t - tm) / P + .5) % 1 - .5; cy = np.floor((t - tm) / P + .5); d = ltd(ph, res, cy, P, W)
        gd = dips(N, P, tm, N.v); tot = float((T + boost(G, b))[j, i]); r.setdefault('dip_vs_pulse', []).append([round(gd[0], 1), round(tot, 1), round(gd[1], 3), gd[2], round(gd[3]), round(gd[4], 2)])
        if gd[0] > tot + 10 and gd[4] >= .7: d = (gd[1], 4.6 * gd[2] / P / .8, gd[3], np.sqrt(gd[0]))     # a plain narrow dip beats every tidal shape at every phase: an eclipse, mask it
        if d is None: break
        ecl.append((d[0], d[1] * .5 + .06 / P + .15 * d[1], d[2], d[3])); N = Noise(make(S0), dt); N.fit([np.zeros((len(t), 0)) for _, t, _ in N.seg])
    r['ecl'] = [[round(float(z), 4) for z in x] for x in ecl]; (T, al, be), G, b, _ = scan(N, P); j = np.unravel_index(np.argmax(T + boost(G, b)), T.shape)[0]
    flo = max(2.2 / (W * P), 1.5); S1, r['npw'] = prewhiten(S0, flo, mask); r['flo'] = flo
    N = Noise(make(S1), dt); D = design(N.seg, tab, tm, P, phis[j], w); y0 = [s[2] for s in N.seg]; f = np.arange(.15, min(flo, 4), .01); A = np.zeros(len(f))
    for (s, t, y) in N.seg: z = y - np.polyval(np.polyfit(t - t.mean(), y, 2), t - t.mean()); A += np.abs(np.exp(-2j * np.pi * f[:, None] * t[None]) @ z / len(t)) * np.sqrt(f)
    N.fit(D, f[np.argmax(A)]); r['th'] = [float(z) for z in N.th]
    # observed
    wok = np.array([abs((x - w + 90) % 180 - 90) <= 20 for x in WG]); wind = lambda T, c: T[np.abs((phis - c + .5) % 1 - .5) <= tol + 1e-9].max()
    obs = []
    for dp in dP: (T, al, be), G, b, Gs = scan(N, P + dp); obs.append((T, al, be, G, b, Gs, P + dp))
    near = np.abs(phis) <= tol + 1e-9; TT = [x[0] + boost(x[3], x[4]) for x in obs]; Sp = [x[near][:, wok].max() for x in TT]; k = int(np.argmax(Sp)); T, al, be, G, b, Gs, Pk = obs[k]; r['Tpred'] = float(T[near][:, wok].max()); r['Tpred_tot'] = float(Sp[k]); r['dP'] = float(Pk - P)
    Tk = TT[k]; Tf = Tk[:, wok].max(1); jj = np.where(near, Tf, -1).argmax(); ii = np.where(wok, Tk[jj], -1).argmax(); c = (al[jj, ii], be[jj, ii]); m = shape(tab, c, WG[ii]); r['off'] = float(phis[jj]); r['amp'] = float(np.ptp(m)); r['s2'] = float(c[1] / 1.5 / max(c[0] + c[1] * 2 / 3, 1e-9))
    prof = Tk[near].max(0); wb = WG[prof.argmax()]; r['w_lc_grid'] = float(wb); r['Tnear_free'] = float(prof.max())
    kk = int(np.argmax([x.max() for x in TT])); Ta = TT[kk]; ja, ia = np.unravel_index(np.argmax(Ta), Ta.shape); r['Tany'] = float(obs[kk][0][ja, ia]); r['Tany_tot'] = float(Ta.max()); r['rho'] = r['Tpred_tot'] / max(r['Tany_tot'], 1e-9); r['rho_w'] = float(prof.max()) / max(r['Tany_tot'], 1e-9); r['any_off'] = float(phis[ja]); r['any_w'] = float(WG[ia]); ma = shape(tab, (obs[kk][1][ja, ia], obs[kk][2][ja, ia]), WG[ia]); r['any_amp'] = float(np.ptp(ma)); r['any_dP'] = float(obs[kk][6] - P)
    # repeat test: does every stretch of data that should show the pulse show it?
    q = wok.nonzero()[0]; U = np.array([1, 0, 0, 0.]) * c[0] + c[1] * np.array([-1 / 3, np.cos(2 * WG[ii] * D2R), -np.sin(2 * WG[ii] * D2R), 0]); bm = (b[jj, 3] - G[jj, 3] @ U) / (G[jj, 3, 3] + 1 / 400. ** 2); U[3] = bm; ex = np.array([U @ g[jj] @ U for g, _ in Gs]); go = np.array([2 * U @ x[jj] - U @ g[jj] @ U for g, x in Gs]); r['nexp'] = int(np.sum(ex > 4)); r['nrep'] = int(np.sum((ex > 4) & (go > .3 * ex))); r['top'] = float(ex.max() / max(ex.sum(), 1e-9))
    r['_exgo'] = np.array([ex, np.array([U @ x[jj] for g, x in Gs])]); r['secs'] = [int(z[0]) for z in N.seg]
    tt = np.concatenate([s[1] for s in N.seg]); ph = (tt - tm) / Pk - phis[jj]; cy = np.round(ph); core = np.abs(ph - cy) < max(.5 * W, .02); r['passages'] = int(sum(np.sum(core & (cy == z)) * dt / P > .5 * 2 * max(.5 * W, .02) for z in np.unique(cy)))
    # orientation profile, finer, with its error scaled by the null below
    wf = np.arange(0, 180, 3.); Tw = (solve(G[near], b[near], wf)[0] + boost(G[near], b[near])).max(0)
    # sensitivity: peak-to-peak of an i=60 deg pulse with expected T = 1
    v3 = np.array([1 - 1.125, 1.125 * np.cos(2 * w * D2R), -1.125 * np.sin(2 * w * D2R), 0]); j0 = np.argmin(np.abs(phis)); g3 = G[j0] - np.outer(G[j0][:, 3], G[j0][:, 3]) / (G[j0][3, 3] + 1 / 400. ** 2); unit = np.sqrt(max(v3 @ g3 @ v3, 1e-30)) / np.ptp(tidal(tab, 1, .75, w))
    # free periodic shape
    M = int(np.clip(round(2.2 / W), 4, 24)); GF = 0; bF = 0
    for kq, (_, t, _) in enumerate(N.seg): x = 2 * np.pi * (t - tm)[:, None] / Pk * np.arange(1, M + 1); B = np.c_[np.cos(x), np.sin(x)]; GF = GF + B.T @ (N.C[kq] @ B); bF = bF + B.T @ N.v[kq]
    r['Tharm'] = float(bF @ np.linalg.solve(GF + np.eye(2 * M) * 1e-7, bF)); r['M'] = M
    # null: same star, same shape, wrong periods (all phases) and wrong phases at the right period
    kb = obs[kk]; q4 = kb[1][ja, ia] * np.array([1, 0, 0, 0.]) + kb[2][ja, ia] * np.array([-1 / 3, np.cos(2 * WG[ia] * D2R), -np.sin(2 * WG[ia] * D2R), 0]); q4[3] = (kb[4][ja, 3] - kb[3][ja, 3] @ q4) / (kb[3][ja, 3, 3] + 1 / 400. ** 2)
    v2 = [N.v[z] - N.C[z].astype(float) @ (tab4[look((s[1] - tm) / kb[6] - phis[ja])] @ q4) for z, s in enumerate(N.seg)]; m1 = []; m2 = []; gd = dips(N, P, tm, v2); r['extra_dip'] = [float(z) for z in gd]
    rng = np.random.default_rng(seed); n1 = []; n2 = []; cen = np.arange(-.5, .5, max(2 * tol, .04)); J = len(phis); nper = int(max(36, min(nper, 100 * 60 / J))) if Kp == 1 else int(max(30, min(nper, 100 * 60 / J) / 1.7)); rat = []
    while len(rat) < nper:
        x = np.exp(rng.uniform(np.log(.62), np.log(1.6)))
        if min(abs(x - 1), abs(x - 2 / 3) * 1.5, abs(x - 1.5) / 1.5) > .04: rat.append(x)
    for x in rat:
        TA = []; TB = []; cc = cen + rng.uniform(0, .04)
        for dp in (dP if Kp > 1 else [0.]): GG, bb, br = gram(N, tab4, tm, (P + dp) * x, phis, v2); TA.append(solve(GG, bb, WG)[0]); TB.append(solve(GG, br, WG)[0])
        for TX, a1, a2 in ((TA, m1, m2), (TB, n1, n2)): a2.append(max(z.max() for z in TX)); q = [z[:, wok].max(1) for z in TX]; a1 += [max(wind(z, c0) for z in q) for c0 in cc]
    n3 = [max(x[0][:, wok].max(1)[np.abs((phis - c0 + .5) % 1 - .5) <= tol + 1e-9].max() for x in obs) for c0 in cen if abs(c0) > 2 * tol + .5 * W]; n1, n2, m1, m2 = map(np.array, (n1, n2, m1, m2)); r['p_raw'] = float((1 + np.sum(m1 >= r['Tpred'])) / (1 + len(m1))); r['raw_anymax'] = float(m2.max())
    r['p'] = float((1 + np.sum(n1 >= r['Tpred'])) / (1 + len(n1))); r['nnull'] = len(n1); sq = np.sqrt(n1); r['z'] = float((np.sqrt(r['Tpred']) - np.median(sq)) / (1.4826 * np.median(np.abs(sq - np.median(sq))) + .3)); r['n99'] = float(np.quantile(n1, .99)); r['nmax'] = float(n1.max()); r['nwrongphase'] = float(max(n3)) if n3 else None; r['any_nullmax'] = float(n2.max()); r['any_null90'] = float(np.quantile(n2, .9)); r['nper'] = nper
    lam = max(1., np.median(n1) / 2.5); r['lam'] = float(lam); r['amp_sec'] = {int(z): [float(np.sum(r['_exgo'][1][np.array(r['secs']) == z]) / max(np.sum(ex[np.array(r['secs']) == z]), 1e-9)), float(np.sqrt(max(1., np.median(n1) / 2.5) / max(np.sum(ex[np.array(r['secs']) == z]), 1e-9)))] for z in sorted(set(r['secs']))}; r['limit'] = float(np.sqrt(max(r['n99'], 9)) / unit); best = Tw.argmax(); wk = wf[best]; inn = Tw > Tw[best] - lam; dd = np.abs((wf - wk + 90) % 180 - 90); r['w_lc'] = float(wk); r['w_lc_e'] = float(max(dd[inn].max() if inn.any() else 0, 3.)); r['dw'] = float((wk - w + 90) % 180 - 90)
    if full:
        cf = np.linalg.solve(GF + np.eye(2 * M) * 1e-7, bF); fr = lambda t: (lambda x: np.c_[np.cos(x), np.sin(x)] @ cf)(2 * np.pi * (t - tm)[:, None] / Pk * np.arange(1, M + 1)); r['_yfree'] = np.concatenate([s[2] - a for s, a in zip(N.seg, N.trend([fr(s[1]) for s in N.seg], slow=False))])
        yr = []
        for s in N.seg: yr.append(s[2] - np.polyval(np.polyfit(s[1] - s[1].mean(), s[2], 1), s[1] - s[1].mean()))
        r['_yraw'] = np.concatenate(yr)
        mg = shape(tab, c, WG[ii]) + bm * (tab[:, 3:5] @ beam(w)); pm = [mg[look((s[1] - tm) / Pk - phis[jj])] for s in N.seg]; tr = N.trend(pm, slow=False); r['_t'] = tt; r['_ph'] = ((tt - tm) / P + .5) % 1 - .5; r['_y'] = np.concatenate([s[2] - a for s, a in zip(N.seg, tr)]); r['_sec'] = np.concatenate([np.full(len(s[1]), s[0]) for s in N.seg]); r['_mod'] = mg; r['_any'] = ma; r['_phis'] = phis; r['_Tph'] = Tf; r['_Tphfree'] = T.max(1); r['_n1'] = n1; r['_n2'] = n2
    return r
