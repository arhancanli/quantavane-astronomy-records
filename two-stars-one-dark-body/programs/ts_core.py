"""Common functions of the second program (joint fit). Units: mas, days since J2017.5 (JD 2457936.875), km/s, solar masses.
Only the files in ../data are read."""
import os, csv, json
import numpy as np
from scipy.optimize import least_squares, brentq
HERE = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.join(HERE, '..', 'data', ''); RES = os.path.join(HERE, '..', 'results', '')
S1, S2 = '1990304238868416256', '743703484570197760'
YR = 365.25; KM_AU = 1.495978707e8; MJ = 1047.57          # Jupiter masses in one solar mass
HOST = {S1: (.82, .05), S2: (.76, .05)}                    # mass of the brighter star of the pair and its error
START = {S1: (30.1249, .1216, -9.878, 684.5, .37, 119.8), S2: (7.57078, .0747, -2.04, 1736., .27, -371.)}

def rows(name): return list(csv.DictReader(open(DATA + name)))
def transit_means(name):
    """one position per passage over the focal plane: weighted mean of the CCDs used by Gaia's own solution, outliers beyond 4 sigma left out"""
    T = {}
    for r in rows(name): T.setdefault(r['transit_id'], []).append(r)
    out = []
    for q in T.values():
        x, e, u, p = [np.array([float(r[k]) for r in q]) for k in ('centroid_pos_al', 'centroid_pos_error_al', 'used_by_agis_al', 'scan_pos_angle')]
        ok = np.isfinite(x) & np.isfinite(e) & (e > 0) & (u > 0) & np.isfinite(p)
        if ok.sum() < 3: continue
        x, e, p = x[ok], e[ok], p[ok]; m = np.median(x); s = max(1.4826*np.median(abs(x-m)), np.median(e)); k = abs(x-m) < 4*s; x, e, p = x[k], e[k], p[k]
        w = 1/e**2; m = (w*x).sum()/w.sum(); sc = max(1., np.sqrt((w*(x-m)**2).sum()/max(1, len(x)-1)))
        out.append((float(q[0]['time_days']), np.radians(np.mean(p)), float(q[0]['parallax_factor_al']), m, sc/np.sqrt(w.sum())))
    a = np.array(out).T; a = a[:, np.argsort(a[0])]
    return dict(t=a[0], psi=a[1], f=a[2], w=a[3], s=a[4])
def positions(star): return transit_means('positions_%s.csv' % star)
def velocities(star):
    a = np.array([[float(r[k]) for k in ('time_days', 'radial_velocity', 'radial_velocity_error', 'vbroad')] for r in rows('velocities_%s.csv' % star) if r['rv_validity_flag'] == '1' and np.isfinite(float(r['radial_velocity']))]).T
    a = a[:, np.argsort(a[0])]; return dict(t=a[0], v=a[1], e=a[2], vb=a[3])
def ecc(M, e):
    """Kepler's equation"""
    M = np.mod(M+np.pi, 2*np.pi)-np.pi; E = M+e*np.sin(M)/(1-np.sin(M+e)+np.sin(M)) if np.isscalar(e) and e < .95 else M+e*np.sign(M)*.85
    for _ in range(12):
        d = np.clip((E-e*np.sin(E)-M)/(1-e*np.cos(E)), -1, 1); E = E-d
        if np.max(abs(d)) < 1e-10: break
    return E
def XY(t, P, e, Tp): E = ecc(2*np.pi*(t-Tp)/P, e); return np.cos(E)-e, np.sqrt(1-e*e)*np.sin(E)
def rvb(t, P, e, Tp):
    """velocity = C (cos nu + e) + H sin nu, with C = K cos w and H = -K sin w"""
    E = ecc(2*np.pi*(t-Tp)/P, e); c = (np.cos(E)-e)/(1-e*np.cos(E)); return c+e, np.sqrt(1-e*e)*np.sin(E)/(1-e*np.cos(E))
def base(d, deg=1):
    """place, proper motion, parallax; deg > 1 adds a curved path"""
    s, c, t = np.sin(d['psi']), np.cos(d['psi']), d['t']/YR; col = [s, c, t*s, t*c, d['f']]
    for k in range(2, deg+1): col += [(t**k)*s, (t**k)*c]
    return np.array(col).T
def orb(d, P, e, Tp): X, Y = XY(d['t'], P, e, Tp); s, c = np.sin(d['psi']), np.cos(d['psi']); return np.array([X*c, X*s, Y*c, Y*s]).T   # Thiele-Innes A, B, F, G
def campbell(q):
    """A, B, F, G -> size, inclination, argument of periastron, node (degrees)"""
    A, B, F, G = q; u = (A*A+B*B+F*F+G*G)/2; v = A*G-B*F; a = np.sqrt(u+np.sqrt(max(u*u-v*v, 0))); wp, wm = np.arctan2(B-F, A+G), np.arctan2(-B-F, A-G)
    return a, np.degrees(np.arccos(np.clip(v/a**2, -1, 1))), np.degrees((wp+wm)/2) % 360, np.degrees((wp-wm)/2) % 360
def thiele(a, i, w, O):
    ci, cw, sw, cO, sO = np.cos(np.radians(i)), np.cos(np.radians(w)), np.sin(np.radians(w)), np.cos(np.radians(O)), np.sin(np.radians(O))
    return a*np.array([cw*cO-sw*sO*ci, cw*sO+sw*cO*ci, -sw*cO-cw*sO*ci, -sw*sO+cw*cO*ci])
def wls(D, y, s): A, b = D/s[:, None], y/s; q, *_ = np.linalg.lstsq(A, b, rcond=None); r = b-A@q; return q, float(r@r)
def dark(a0, P, plx, Mb):
    """mass of a dark body (solar masses) from the orbit of the light a0 (mas) around a pair of mass Mb"""
    f = (a0/plx)**3/(P/YR)**2; return brentq(lambda m: m**3/(Mb+m)**2-f, 1e-9, f+1e4)
def derive(p, q, qr, M1):
    """from the fitted numbers to masses, tilts and the velocity to expect"""
    b = len(q)-8; a1, i1, w1, O1 = campbell(q[b:b+4]); a2, i2, w2, O2 = campbell(q[b+4:b+8]); plx = q[4]; K1 = np.hypot(qr[1], qr[2]); wr = np.degrees(np.arctan2(-qr[2], qr[1])) % 360
    aK = K1*p[0]*86400*np.sqrt(1-p[1]**2)/(2*np.pi)/KM_AU/np.sin(np.radians(i1))*plx; fm = 1.036149e-7*K1**3*p[0]*(1-p[1]**2)**1.5/np.sin(np.radians(i1))**3
    M2 = brentq(lambda m: m**3/(M1+m)**2-fm, 1e-4, 20); Mb = M1+M2; m3 = dark(a2, p[3], plx, Mb); K2 = 2*np.pi*(a2/plx)*KM_AU*np.sin(np.radians(i2))/(p[3]*86400*np.sqrt(1-p[4]**2))
    r = np.radians; ci = lambda s: np.cos(r(i1))*np.cos(r(i2))+np.sin(r(i1))*np.sin(r(i2))*np.cos(r(O1-O2+s)); ab = (Mb*(p[0]/YR)**2)**(1/3); mu = M2/Mb; e = p[1]
    ac = ab*(1.6+5.1*e-2.22*e*e+4.12*mu-4.27*e*mu-5.09*mu*mu+4.61*e*e*mu*mu); a = ((Mb+m3)*(p[3]/YR)**2)**(1/3)      # Holman & Wiegert 1999, eq. 3
    return dict(a1=a1, i1=i1, wA=w1, Om1=O1, K1=K1, wRV=wr, R=a1/aK, M2=M2, Mb=Mb, P1=p[0], e1=p[1], P2=p[3], e2=p[4], a2=a2, i2=i2, w2=w2, Om2=O2, m3=m3*MJ, Kdark=K2, plx=plx, im1=np.degrees(np.arccos(np.clip(ci(0), -1, 1))), im2=np.degrees(np.arccos(np.clip(ci(np.pi*180/np.pi), -1, 1))), aAU=a, ab=ab, ac=ac, ratio=a/ac, ratio_peri=a*(1-p[4])/ac)
def save(name, obj): os.makedirs(RES, exist_ok=True); json.dump(obj, open(RES+name, 'w'), default=float, indent=0)
def result(name): return json.load(open(RES+name))
