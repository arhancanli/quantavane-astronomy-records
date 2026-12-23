"""program 3: own core. Own parser, own Sun, own velocity geometry, own chance simulation. Shares no code with programs 1 and 2."""
import re, csv, os, json, warnings
warnings.filterwarnings("ignore", message="Mean of empty slice")
import numpy as np
from scipy.special import ive
H = os.path.dirname(os.path.abspath(__file__)); B = os.path.dirname(H)
K = 4.74047
# own Sun: R0 GRAVITY 2019; Sgr A* motion Reid & Brunthaler 2020; radial 11.1 Schoenrich 2010
R0, Z0 = 8.178, 0.0208
SUN = np.array([11.1, 6.411 * K * R0, 7.25 + 0.0 * R0])
rng0 = np.random.default_rng(20261224)

def galmat():
    """equatorial J2000 -> galactic from pole and node angles (own construction)"""
    ap, dp, lc = np.radians([192.85948, 27.12825, 122.93192])
    zg = np.array([np.cos(dp) * np.cos(ap), np.cos(dp) * np.sin(ap), np.sin(dp)])
    ncp = np.array([0, 0, 1.])
    u = ncp - zg * zg[2]; u /= np.linalg.norm(u)          # towards l = lc
    w = np.cross(zg, u)                                    # l = lc + 90
    xg = np.cos(lc) * u - np.sin(lc) * w; yg = np.sin(lc) * u + np.cos(lc) * w
    return np.array([xg, yg, zg])
M = galmat()

def nvec(l, b):
    l, b = np.radians(l), np.radians(b)
    return np.array([np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)])
N0 = nvec(169.3, -2.8)
COS = 0.8

def tab_a1():
    """own parser of del Pino Table A.1 text (quasar-corrected columns)"""
    f = B + '/data/third_tableA1.json'          # what this parser read from the text of the paper; the paper itself is not in the package
    if os.path.exists(f) and not os.path.exists(B + '/data/delpino.txt'): return {k: dict(v, pm=tuple(v['pm']), e=tuple(v['e']), vl=tuple(v['vl']) if v['vl'] else None) for k, v in json.load(open(f)).items()}
    t = open(B + '/data/delpino.txt').read()
    t = t[t.index('Table A.1.Systemic'):]; t = t[:t.index('Notes.D')].replace('\u2212', '-').replace('\u2013', '~')
    pat = re.compile(r'^(.*?)\s(\d+)\s(\d+)\s(\d+\.\d)\s?((?:[+-]\d+\.\d+(?:±\d+\.\d+)?){6})\s*(.*)$'); out = {}
    for L in t.splitlines():
        m = pat.match(L.strip())
        if not m: continue
        v = [float(x) for x in re.findall(r'[+-]\d+\.\d+|(?<=±)\d+\.\d+', m[5])]
        if len(v) != 10: print('BAD', L); continue
        nm = re.sub('[§∗]', '', m[1]).strip()
        if nm == 'screened': continue
        nm = re.sub(r'(?<=[a-zIVX])[abc]$', '', nm) if nm.split()[-1] in ('IIb', 'IIIb', 'IIc', 'IIa', 'Berenicesc') or nm.endswith('Berenicesc') else nm
        vl = re.match(r'(\d+)\s?([+-]?\d+\.?\d*)±(\d+\.?\d*)', m[6].replace('~', '-'))
        out[nm.replace('ö', 'o')] = dict(pm=(v[5], v[7]), e=(v[6], v[8]), rho=v[9], N=int(m[3]), S=float(m[4]), vl=(float(vl[2]), float(vl[3])) if vl else None, Dtab=float(m[2]))
    return out

CLASS = ['LMC', 'Sagittarius', 'Ursa Minor', 'Draco', 'Sculptor', 'Sextans', 'Carina', 'Fornax', 'Leo II', 'Leo I']
LMC_RULE = ['Carina II', 'Carina III', 'Horologium I', 'Hydrus I', 'Phoenix II', 'Reticulum II']
SKIP = ['Sagittarius II', 'Ursa Major III']       # may be star clusters
FARSKIP = 300.
F = lambda s: float(s) if s not in ('', 'nan', None) else np.nan

def load():
    A = tab_a1(); rows = {}
    for r in csv.DictReader(open(B + '/data/lvdb_used.csv')):
        if r['table'] in ('dwarf_mw', 'dwarf_local_field', 'dwarf_m31') or 'mw' in r['table'] or 'ambig' in r['table']: rows.setdefault(r['name'].replace('ö', 'o').replace('Boötes', 'Bootes'), r)
    S = []; miss = []
    for nm in list(dict.fromkeys(CLASS + list(A))):
        r = rows.get(nm) or rows.get(nm + ' I') or rows.get(nm.replace('Berenices', 'Berenices I'))
        if r is None: miss.append(nm); continue
        a = A.get(nm); D = F(r['distance']); eD = np.nanmean([F(r['distance_em']), F(r['distance_ep'])]); eD = eD if eD == eD and eD > 0 else 0.05 * D
        v, ev = F(r['vlos_systemic']), np.nanmean([F(r['vlos_systemic_em']), F(r['vlos_systemic_ep'])])
        d3 = (F(r['pmra']), F(r['pmdec'])), (np.nanmean([F(r['pmra_em']), F(r['pmra_ep'])]), np.nanmean([F(r['pmdec_em']), F(r['pmdec_ep'])]))
        if a: pm, e, rho = a['pm'], a['e'], a['rho']
        else: pm, e, rho = d3[0], d3[1], 0.
        if a and a['vl']: v, ev = a['vl']
        d = dict(n=nm, ra=F(r['ra']), dec=F(r['dec']), D=D, eD=eD, v=v, ev=ev if ev == ev else 2., pm=np.array(pm), e=np.array(e), rho=rho, dr4=bool(a), pm3=np.array(d3[0]), e3=np.array(d3[1]), MV=F(r['M_V']), grp='classical' if nm in CLASS else 'faint')
        if nm == 'LMC': d.update(pm=np.array([1.843, .347]), e=np.array([.006, .015]), rho=0., dr4=True)
        S.append(d)
    out = []
    for d in S:
        X = pos(d, np.array([d['D']]))[0]; d['rg'] = float(np.linalg.norm(X))
        if d['rg'] > FARSKIP or d['n'] in SKIP: continue
        a, dl = np.radians(d['ra']), np.radians(d['dec'])
        d['novl'] = not d['v'] == d['v']
        if d['novl']: d['v'] = float(-(SUN @ base(d)[0])); d['ev'] = 120.
        out.append(d)
    if miss: print('not in catalogue:', miss)
    return out

def base(d):
    a, x = np.radians(d['ra']), np.radians(d['dec'])
    r = [np.cos(x) * np.cos(a), np.cos(x) * np.sin(a), np.sin(x)]; e = [-np.sin(a), np.cos(a), 0]; n = [-np.sin(x) * np.cos(a), -np.sin(x) * np.sin(a), np.cos(x)]
    return M @ np.array(r), M @ np.array(e), M @ np.array(n)
def pos(d, D): return D[:, None] * base(d)[0] + np.array([-R0, 0, Z0])
def vel(d, D, pm, v):
    r, e, n = base(d); return v[:, None] * r + K * D[:, None] * (pm[:, :1] * e + pm[:, 1:] * n) + SUN
def obs(d, D, V):
    """inverse: velocity -> proper motion and radial velocity"""
    r, e, n = base(d); U = V - SUN; return np.stack([U @ e, U @ n], 1) / (K * D[:, None]), U @ r
def cov(e, rho, sysm=0.): return np.array([[e[0]**2, rho * e[0] * e[1]], [rho * e[0] * e[1], e[1]**2]]) + np.eye(2) * sysm**2
def pole(X, V): L = np.cross(X, V); return L / np.linalg.norm(L, axis=-1, keepdims=True)
def vt(X, V):
    u = X / np.linalg.norm(X, axis=-1, keepdims=True); vr = (V * u).sum(-1); return np.sqrt(np.maximum((V**2).sum(-1) - vr**2, 0))
def lb(p): return float(np.degrees(np.arctan2(p[1], p[0])) % 360), float(np.degrees(np.arcsin(p[2] / np.linalg.norm(p))))
def frame(X):
    u = X / np.linalg.norm(X, axis=-1, keepdims=True); a = np.cross(u, np.array([.3, .5, .81])); a /= np.linalg.norm(a, axis=-1, keepdims=True); return u, a, np.cross(u, a)
def reach(X, n=N0, c=COS):
    """chance that a random direction of motion puts the pole into the cone round +n"""
    u = X / np.linalg.norm(X); s = np.sqrt(max(1 - (u @ n)**2, 0)); return 0. if s <= c else float(np.arccos(c / s) / np.pi)

ST = 130.
def draws(d, N, rng, pm=None, C=None):
    """posterior draws given the data under random orbits: returns poles, weights, positions, velocities"""
    C = cov(d['e'], d['rho']) if C is None else C; pm = d['pm'] if pm is None else pm
    D = np.abs(rng.normal(d['D'], d['eD'], N)); p = rng.multivariate_normal(pm, C, N); v = rng.normal(d['v'], d['ev'], N); X = pos(d, D); V = vel(d, D, p, v)
    w = np.exp(-vt(X, V)**2 / 2 / ST**2) * (D / d['D'])**2; w = w if w.sum() > 0 else np.ones(N)
    return pole(X, V), w / w.sum(), X, V
def wq(x, w, q): i = np.argsort(x); c = np.cumsum(w[i]); return np.interp(q, c / c[-1], x[i])
