# Library of the second program. Nothing is imported from the first program.
# Differences on purpose: waveform SEOBNRv4_opt (lalsimulation), Kerr tones from Leaver's continued fraction, FFT filtering, 2048 Hz, median Welch noise,
# grids instead of chains, proper Gaussian amplitude prior (every template has expected Bayes factor 1 on noise).
import os
for k in ('OMP_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'OPENBLAS_NUM_THREADS'): os.environ.setdefault(k, '1')
import numpy as np, json, time, sys
from scipy.linalg import toeplitz, solve_triangular
from scipy.special import ive, logsumexp
from scipy.stats import norm
H = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); RD = os.environ.get('AREA_STRAIN', H + '/strain_data'); D = os.environ.get('AREA_WORK', H + '/work'); FIRST = os.environ.get('AREA_FIRST', H + '/first')
MS = 4.925490947641267e-6
TG = {t['name']: t for t in json.load(open(RD + '/targets.json'))}
N9 = 'GW250331_013448 GW250813_021200 GW251116_232221 GW250727_180329 GW251105_125919 GW250904_102208 GW251117_213833 GW250727_200148 GW250904_033307'.split()
s1 = lambda a: np.sqrt(np.maximum(0, 1 - np.asarray(a) ** 2))

# ---------- Kerr l=m=2 n=0 by Leaver's continued fraction (2M = 1 units inside) ----------
def _leaver(a, w0, s=-2, l=2, m=2, N=300):
    from scipy.optimize import root
    b = np.sqrt(1 - 4 * a * a) if a > 0 else 1.0
    k1 = abs(m - s) / 2; k2 = abs(m + s) / 2
    def ang(A, w):
        c = a * w; n = np.arange(0, 60); al = -2 * (n + 1) * (n + 2 * k1 + 1)
        be = n * (n - 1) + 2 * n * (k1 + k2 + 1 - 2 * c) - (2 * c * (2 * k1 + s + 1) - (k1 + k2) * (k1 + k2 + 1)) - (c * c + s * (s + 1) + A)
        ga = 2 * c * (n + k1 + k2 + s); f = 0
        for i in range(59, 0, -1): f = al[i - 1] * ga[i] / (be[i] - f)
        return be[0] - f
    def rad(A, w):
        n = np.arange(0, N); i = 1j
        c0 = 1 - s - i * w - 2 * i / b * (w / 2 - a * m); c1 = -4 + 2 * i * w * (2 + b) + 4 * i / b * (w / 2 - a * m)
        c2 = s + 3 - 3 * i * w - 2 * i / b * (w / 2 - a * m)
        c3 = w * w * (4 + 2 * b - a * a) - 2 * a * m * w - s - 1 + (2 + b) * i * w - A + (4 * w + 2 * i) / b * (w / 2 - a * m)
        c4 = s + 1 - 2 * w * w - (2 * s + 3) * i * w - (4 * w + 2 * i) / b * (w / 2 - a * m)
        al = n * n + (c0 + 1) * n + c0; be = -2 * n * n + (c1 + 2) * n + c3; ga = n * n + (c2 - 3) * n + c4 - c2 + 2; f = -1
        r = -1.0
        for j in range(N - 1, 0, -1): r = ga[j] / (be[j] - al[j] * r) if j < N - 1 else ga[j] / be[j]
        return be[0] / al[0] - r
    def F(v):
        w = v[0] + 1j * v[1]; A = v[2] + 1j * v[3]; x = ang(A, w); y = rad(A, w); return [x.real, x.imag, y.real, y.imag]
    r = root(F, w0, tol=1e-11); return r.x, np.abs(F(r.x)).max()
def qnm_table():
    fn = D + '/qnm_ref.npz'
    if not os.path.exists(fn):
        A = np.r_[np.arange(0, .981, .01)]; v = np.array([.7473, -.1779, 4., 0.]); o = []; e = 0
        for a in A: v, r = _leaver(a / 2, v); o.append((v[0] / 2, v[1] / 2)); e = max(e, r)
        o = np.array(o); np.savez(fn, a=A, w=o[:, 0], tau=-1 / o[:, 1], err=e)
    z = np.load(fn); return z['a'], z['w'], z['tau'], float(z['err'])
_A, _W, _TAU, QERR = qnm_table()
kerr = lambda a: (np.interp(a, _A, _W), np.interp(a, _A, _TAU))
def ftau(lnA, a):
    """lnA = ln(m^2 (1+s)/2), detector frame, solar masses -> frequency Hz, damping time s, mass"""
    m = np.exp(np.asarray(lnA) / 2) / np.sqrt((1 + s1(a)) / 2); w, t = kerr(a); return w / (2 * np.pi * m * MS), t * m * MS, m

# ---------- strain ----------
FS = 2048
class Det:
    def __init__(s, name, ifo, fs=FS, flo=18., psd='median'):
        z = np.load(f'{RD}/strain/{name}_{ifo}.npz'); x = np.nan_to_num(z['x'].astype(float)) * 1e21; s.key = name + ifo; r = 4096 // fs
        n = len(x); X = np.fft.rfft(x * np.r_[np.hanning(8192)[:4096], np.ones(n - 8192), np.hanning(8192)[4096:]]); f = np.fft.rfftfreq(n, 1 / 4096)
        X *= .5 * (1 + np.tanh((f - flo) / 1.5)); m = n // r; s.x = np.fft.irfft(X[:m // 2 + 1], m) / r; s.fs = fs; s.t0 = float(z['t0']) - TG[name]['gps']; s.dq = z['dq']
        L = 8 * fs; w = np.hanning(L); w /= np.sqrt((w ** 2).mean()); P = []
        for i in range(0, m - L + 1, L // 2):
            a = s.t0 + i / fs
            if a + 8 < -8 or a > 8: P.append(np.abs(np.fft.rfft(s.x[i:i + L] * w)) ** 2 / L)
        P = np.array(P); f = np.fft.rfftfreq(L, 1 / fs); S = np.median(P, 0) / np.log(2) if psd == 'median' else P.mean(0)
        g = np.median(S[(f > 24) & (f < 30)]); lo = f < 21; S[lo] = np.maximum(S[lo], g * (1 + 50 * np.minimum(1, (21 - f[lo]) / 4))); hi = f > .93 * fs / 2; S[hi] = np.maximum(S[hi], np.median(S[(f > .85 * fs / 2) & (f < .93 * fs / 2)])); s.R = np.fft.irfft(S, L); s.S = S; s.ff = f; s.C = {}
    def Li(s, n):
        if n not in s.C: s.C[n] = solve_triangular(np.linalg.cholesky(toeplitz(s.R[:n])), np.eye(n), lower=True)
        return s.C[n]
    def cut(s, a, b):
        i = int(np.ceil((a - s.t0) * s.fs - 1e-6)); j = int(np.ceil((b - s.t0) * s.fs - 1e-6)); return s.t0 + np.arange(i, j) / s.fs, s.x[i:j]

# ---------- marginal likelihoods for two free quadratures ----------
def quad(y, X, Z):
    """y (..., n), X, Z (n, k) whitened: matched loudness^2 (..., k) and ln sqrt(det) of the 2x2 Gram matrix"""
    a = (X ** 2).sum(0); c = (Z ** 2).sum(0); b = (X * Z).sum(0); d = np.maximum(a * c - b * b, 1e-30); u = y @ X; v = y @ Z
    return (c * u * u - 2 * b * u * v + a * v * v) / d, .5 * np.log(d)
def lnB(r2, ld, kind, s=6.):
    """'gauss': quadratures Gaussian in units of loudness, width s: proper, noise favours nothing. 'loud': flat in loudness (as program 1).  'amp': flat in the two quadrature amplitudes at the start time.
    'amp1': flat in amplitude (density 1/amp in the plane)"""
    if kind == 'gauss': return r2 / 2 * s * s / (1 + s * s) - np.log(1 + s * s)
    if kind == 'loud': return r2 / 2 + np.log(ive(0, r2 / 4))
    if kind == 'amp': return r2 / 2 - ld
    if kind == 'amp1': return r2 / 2 + np.log(ive(0, r2 / 4)) - ld / 2
# ---------- grids for the ring ----------
DY = .05; SP = np.linspace(0, .98, 50); LAW = np.arange(-54, 55) * DY; Y = np.arange(-30, 31) * DY
class Ring:
    """one tone in [start, start+dur) on the plane (ln area after, spin); templates whitened once"""
    def __init__(s, dets, t0, c0, dur=.1):
        s.c0 = c0; s.LA = c0 + LAW; f, u, m = ftau(s.LA[:, None], SP[None]); s.f = f.ravel(); s.u = u.ravel(); s.vis = (s.f < 900); s.T = []; s.y = []; s.t0 = t0; s.dur = dur; s.dets = dets
        for d, a in zip(dets, t0):
            t, x = d.cut(a, a + dur); L = d.Li(len(t)); e = np.exp((-1 / s.u + 2j * np.pi * s.f) * (t - a)[:, None]); s.T.append(((L @ e.real).astype(np.float32), (L @ e.imag).astype(np.float32))); s.y.append(L @ x)
        s.G = []
        for X, Z in s.T:
            a = (X.astype(float) ** 2).sum(0); c = (Z.astype(float) ** 2).sum(0); b = (X.astype(float) * Z).sum(0); s.G.append((a, b, c, np.maximum(a * c - b * b, 1e-30)))
    def r2(s, y):
        """list of whitened data (..., n) per detector -> loudness^2 per detector (..., k)"""
        o = []
        for (X, Z), (a, b, c, d), v in zip(s.T, s.G, y): v = np.asarray(v, np.float32); p = v @ X; q = v @ Z; o.append((c * p * p - 2 * b * p * q + a * q * q) / d)
        return o
    def like(s, y=None, kind='gauss'):
        y = s.y if y is None else y; o = 0
        for r, g in zip(s.r2(y), s.G): o = o + np.where(s.vis, lnB(r, .5 * np.log(g[3]), kind), 0. if kind in ('gauss', 'loud') else -50.)
        return o.reshape(o.shape[:-1] + (len(LAW), len(SP)))
    def tone(s, lnA, spin, q):
        """whitened pure tone per detector with loudness and phase q = [(rho, phase), ...]"""
        f, u, _ = ftau(lnA, spin); o = []
        for d, a, (rho, ph) in zip(s.dets, s.t0, q):
            t, _ = d.cut(a, a + s.dur); w = d.Li(len(t)) @ np.exp(-(t - a) / u) .__mul__(np.cos(2 * np.pi * f * (t - a) + ph)); o.append(w * rho / np.sqrt((w ** 2).sum()))
        return o
def plane(L, LA, a, w):
    """likelihood on (ln area after, spin) averaged over the area before (values a, weights w) -> (y, spin)"""
    g = np.arange(np.floor(min(a.min(), LA[0]) / (DY / 2)) - 1, np.ceil(max(a.max(), LA[-1]) / (DY / 2)) + 2) * DY / 2; h = np.histogram(a, bins=np.r_[g - DY / 4, g[-1] + DY / 4], weights=w)[0]; j = h > h.max() * 1e-6; g = g[j]; h = h[j] / h[j].sum()
    m = L.max((-2, -1), keepdims=True); E = np.exp(L - m); x = (g[None] + Y[:, None] - LA[0]) / DY; x = np.clip(x, 0, len(LA) - 1.0001); i = x.astype(int); fr = x - i
    K = np.zeros((len(Y), len(LA)));
    for k in range(len(g)): np.add.at(K, (np.arange(len(Y)), i[:, k]), (1 - fr[:, k]) * h[k]); np.add.at(K, (np.arange(len(Y)), i[:, k] + 1), fr[:, k] * h[k])
    return np.log(np.einsum('ya,...as->...ys', K, E) + 1e-300) + m
def summ(L):
    """L (..., Y): 5, 50, 95 per cent points and share below zero"""
    p = np.exp(L - L.max(-1, keepdims=True)); p[..., 0] *= .5; p[..., -1] *= .5; c = np.concatenate([np.zeros(p.shape[:-1] + (1,)), np.cumsum((p[..., 1:] + p[..., :-1]) / 2, -1)], -1); c /= c[..., -1:]
    f = lambda c: np.r_[np.interp([.05, .5, .95], c, Y), np.interp(0, Y, c)]; return np.apply_along_axis(f, -1, c)
def marg(J): m = J.max((-2, -1), keepdims=True); return np.log(np.exp(J - m).mean(-1) + 1e-300) + m[..., 0]
def zL(J): return np.sqrt(np.maximum(0, 2 * (J.max((-2, -1)) - J[..., Y <= 1e-9, :].max((-2, -1)))))
sig = lambda p: norm.isf(np.clip(p, 1e-300, 1))
pc = lambda q: '%+.0f%% [%+.0f, %+.0f]' % tuple(100 * np.expm1(np.asarray(q)[[1, 0, 2]]))
