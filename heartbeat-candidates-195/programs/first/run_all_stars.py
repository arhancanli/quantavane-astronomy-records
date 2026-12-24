"""Heartbeat stars at Gaia DR4 orbits, full list. Private, CPU, internet on. Reads ranked_full.csv (dataset hb-targets), TESS light curves from MAST with 2 connections. Output: results.jsonl (one line per star), lc/ (binned curves of passing stars only)."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'): os.environ[k]='1'
import sys, json, csv, io, time, glob, threading, urllib.request, urllib.parse, concurrent.futures as cf, warnings, numpy as np; warnings.filterwarnings('ignore')
U={'User-Agent':'python-client'}; TMAX=float(os.environ.get('TMAX',11.2*3600)); NMAX=int(os.environ.get('NMAX',10**9)); SHARD=os.environ.get('SHARD','0/1'); T00=time.time(); WORK=os.environ.get('WORK','/cloud/working'); os.makedirs(WORK+'/data/lc',exist_ok=True)
def get(u, d=None, n=4, to=90):
    for k in range(n):
        try: return urllib.request.urlopen(urllib.request.Request(u, d, U), timeout=to).read()
        except Exception as e: err = e; time.sleep(4 * (k + 1))
    raise err
def mast(svc, par): return json.loads(get('https://mast.stsci.edu/api/v0/invoke', urllib.parse.urlencode(dict(request=json.dumps(dict(service=svc, params=par, format='json', pagesize=2000, page=1)))).encode()))['data']
from astropy.io import fits
H = WORK; TREF = 936.875   # J2017.5 in BTJD
PR = {}
def kep(e, n=4000):
    M = np.linspace(-np.pi, np.pi, n + 1); E = M + e * np.sin(M)
    for _ in range(60): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return M / 2 / np.pi, 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2)), 1 - e * np.cos(E)
def load(sid, ra, de, P, T0, sP, nmax=4):
    fn = f'{H}/data/lc/{sid}.npz'
    if os.path.exists(fn): z = np.load(fn, allow_pickle=False); return z['t'], z['p'], z['s'], z['sec'], str(z['prov']), str(z['tic']), int(z['ns'])
    if sid in PR: S = {int(k): {q: (u, PR[sid][0], 0) for q, u in v.items()} for k, v in PR[sid][1].items()}
    else: S = {k: v for k, v in {}.items()}
    if not S: return None
    def cover(s):   # number of periastron passages expected inside the two orbits of the sector
        m = 1339. + 27.38 * (s - 1) if s < 27 else 2050. + 26.6 * (s - 27) if s < 56 else 2825.8 + 27.0 * (s - 56); x = T0 + P * np.arange(np.floor((m - 13 - T0) / P), np.ceil((m + 13 - T0) / P) + 1); return int((np.abs(np.abs(x - m) - 6.5) < 5.5).sum())
    rk = {'TESS-SPOC': 0, 'SPOC': 0, 'QLP': 1}; sec = sorted(S, key=lambda s: (-min(cover(s), 2) if P > 6 else 0, min(rk[p] for p in S[s]), (s * 7919) % 101))[:nmax]; X = []; pv = []; tic = ''
    for s in sorted(sec):
        p = next(q for q in ('TESS-SPOC', 'SPOC', 'QLP') if q in S[s]); u, tic, _ = S[s][p]
        try:
            with fits.open(io.BytesIO(get('https://mast.stsci.edu/api/v0.1/Download/file?uri=' + urllib.parse.quote(u))), memmap=False) as h:
                d = h[1].data; n = d.names; t = np.array(d['TIME'], float); a = np.array(d['SAP_FLUX'], float); b = np.array(d['PDCSAP_FLUX'], float) if 'PDCSAP_FLUX' in n else a; q = np.array(d['QUALITY'])
        except Exception as ex: pv.append(f'{s}ERR'); continue
        g = np.isfinite(t) & np.isfinite(a) & np.isfinite(b) & ((q & 0b1011111111111) == 0 if p != 'QLP' else q == 0)
        if g.sum() < 200: continue
        t, a, b = t[g], a[g] / np.median(a[g]), b[g] / np.median(b[g]); w = .5 / 24 if P < 3 else 1 / 24
        k = np.r_[0, np.nonzero(np.diff(np.floor(t / w)))[0] + 1, len(t)]; md = np.array([[np.mean(t[i:j]), np.median(b[i:j]), np.median(a[i:j])] for i, j in zip(k[:-1], k[1:])]); X.append(np.c_[md, np.full(len(md), s)]); pv.append(f'{s}{"Q" if p == "QLP" else "T" if p == "TESS-SPOC" else "S"}')
    if not X: return None
    X = np.concatenate(X); X = X[np.argsort(X[:, 0])]; np.savez_compressed(fn, t=X[:, 0], p=X[:, 1].astype('f4'), s=X[:, 2].astype('f4'), sec=X[:, 3].astype('i2'), prov=' '.join(pv), tic=tic, ns=len(S)); return X[:, 0], X[:, 1], X[:, 2], X[:, 3], ' '.join(pv), tic, len(S)
class Fit:
    def __init__(self, t, y, sec, e, w):
        cut = np.r_[0, np.nonzero((np.diff(t) > .6) | (np.diff(sec) != 0))[0] + 1, len(t)]; keep = np.zeros(len(t), bool); segs = []
        for i, j in zip(cut[:-1], cut[1:]):
            if t[j - 1] - t[i] < 2.5 or j - i < 40: continue
            x = t[i:j]; m = np.array([np.median(y[i:j][np.abs(x - a) < .4]) for a in x]); r = y[i:j] - m; s = 1.4826 * np.median(np.abs(r)) + 1e-7; ok = (np.abs(r) < 6 * s) & (x - x[0] > .15) & (x[-1] - x > .1); keep[i:j] = ok; segs.append((i, j))
        lab = np.full(len(t), -1); 
        for n, (i, j) in enumerate(segs): lab[i:j] = n
        self.t, y, lab = t[keep], y[keep].astype(float), lab[keep]; Q = []
        wt = np.ones(len(y))
        for n in range(len(segs)):
            k = lab == n; 
            if k.sum() < 30: wt[k] = 0; continue
            x = self.t[k]; x = 2 * (x - x[0]) / (x[-1] - x[0]) - 1; L = self.t[k][-1] - self.t[k][0]; A = np.polynomial.legendre.legvander(x, 3 if L > 8 else 2 if L > 4 else 1); r = y[k] - np.median(y[k]); d = np.diff(y[k]); s = max(1.4826 * np.median(np.abs(d - np.median(d))) / 1.414, 3e-6); wt[k] = 1 / np.hypot(s, 3e-5); Q.append((k, A))
        self.wt = wt / np.median(wt); self.wt = np.minimum(self.wt, 3); C = np.zeros((len(y), sum(A.shape[1] for _, A in Q))); c = 0
        for k, A in Q: C[k, c:c + A.shape[1]] = A * self.wt[k][:, None]; c += A.shape[1]
        self.Q = np.linalg.qr(C)[0]; self.y0 = y; yy = y * self.wt; self.r = yy - self.Q @ (self.Q.T @ yy); ph, nu, rr = kep(e); self.ph = ph; self.w = np.radians(w); self.B = np.array([np.cos(nu + self.w), rr ** -3, rr ** -3 * np.cos(2 * nu), rr ** -3 * np.sin(2 * nu)]); f = np.abs(rr ** -3 - rr[0] ** -3); self.wid = float((f > .5 * f.max()).mean()); self.base = self.t[-1] - self.t[0] if len(self.t) else 0
    def f(self, P, T0, full=False):
        x = ((self.t - T0) / P + .5) % 1 - .5; b = np.array([np.interp(x, self.ph, z) for z in self.B]).T * self.wt[:, None]; b -= self.Q @ (self.Q.T @ b); a = b[:, 0]; aa = a @ a; r = self.r - a * (a @ self.r) / aa; m = b[:, 1:] - np.outer(a, a @ b[:, 1:] / aa); G = m.T @ m; g = m.T @ r
        try: c = np.linalg.solve(G + np.eye(3) * 1e-9 * np.trace(G), g)
        except Exception: return 0.
        d = c @ g; R = r @ r; F = d / max(R - d, 1e-12); 
        if c[0] + np.hypot(c[1], c[2]) <= 0: F = min(F, 0.)      # tide amplitude must be positive
        if not full: return F
        cb = (a @ (self.r - b[:, 1:] @ c)) / aa; mod = np.array([np.interp(x, self.ph, z) for z in self.B]).T @ np.r_[cb, c]; res = (self.r - b @ np.r_[cb, c]) / self.wt; return F, np.r_[cb, c], x, mod, res
def scan(F, P, sP, T0, off, npm=9):
    nP = int(min(npm, 1 + 2 * np.ceil(3 * sP * F.base / P / (F.wid / 5) / 2))); Ps = P + np.linspace(-3, 3, nP) * sP if nP > 1 else np.array([P]); tm = np.median(F.t); n0 = np.round((tm - T0) / P); return max(((F.f(p, T0 + n0 * P + o), p, T0 + n0 * P + o) for p in Ps for o in off), key=lambda z: z[0])
def one(v, nr=40):
    P, sP, e, w, T0 = float(v['P']), float(v['P_e']), float(v['e']), float(v['w']), float(v['tp']) + TREF; a = load(v['source_id'], v['ra'], v['dec'], P, T0, sP); o = dict(id=v['source_id'], G=float(v['G']), P=P, e=e, w=w, S_pred=float(v['S_ppm']), known=v['known'])
    if a is None: return dict(o, none=1)
    t, p, s, sec, pv, tic, ns = a; o.update(tic=tic, prov=pv, ns=ns); rng = np.random.default_rng(int(v['source_id']) % 2 ** 31)
    for nm, y in (('p', p), ('s', s)):
        F = Fit(t, y, sec, e, w)
        if len(F.t) < 150: o[nm] = None; continue
        tm = np.median(F.t); sig = np.hypot(float(v['tp_e']), (tm - TREF) / P * sP); st = F.wid * P / 5; win = min(max(3 * sig, st), .5 * P); off = np.arange(-win, win + st / 2, st); al = np.arange(0, P, st)
        b = scan(F, P, sP, T0, off); n0 = np.round((tm - T0) / P); allp = scan(F, P, sP, T0, al); d = (allp[2] - (T0 + n0 * P)) / P; d -= np.round(d)
        # fine polish
        x = b
        for q in (.4, .15, .05): x = max([x] + [(F.f(x[1] + i * q * P * F.wid / max(F.base, P) * P / P, x[2] + j * q * st), x[1] + i * q * P * F.wid / max(F.base, P), x[2] + j * q * st) for i in (-1, 0, 1) for j in (-1, 0, 1)], key=lambda z: z[0])
        rd = []; k = 0
        while len(rd) < nr:
            pr = P * rng.uniform(.75, 1.33)
            if abs(pr / P - 1) < .04: continue
            rd.append(scan(F, pr, sP * pr / P, rng.uniform(0, pr), off * pr / P)[0])
        sc = np.array([F.f(P, T0 + n0 * P + z) for z in rng.uniform(win, P - win, 40)]) if win < .3 * P else np.array([0.]); f, c, _, _, res = F.f(x[1], x[2], True); Hh = np.hypot(c[2], c[3]); S = c[1] + Hh; wf = np.degrees(.5 * np.arctan2(-c[3], c[2])) % 180; dw = (wf - w + 90) % 180 - 90
        o[nm] = dict(F=round(b[0], 5), Ffine=round(f, 5), Fall=round(allp[0], 5), dph=round(float(d), 4), win=round(win / P, 4), wid=round(F.wid, 4), r50=round(float(np.median(rd)), 5), r90=round(float(np.percentile(rd, 90)), 5), rmax=round(float(np.max(rd)), 5), nab=int((np.array(rd) >= b[0]).sum()), off90=round(float(np.percentile(sc, 90)), 5), P=x[1], T0=x[2], S=round(S * 1e6, 1), s2i=round(float(Hh / 1.5 / S), 3) if S > 0 else None, wf=round(float(wf), 1), dw=round(float(dw), 1), beam=round(c[0] * 1e6, 1), rms=round(1.4826e6 * float(np.median(np.abs(res))), 1), n=len(F.t), npas=int(len(np.unique(np.round((F.t - x[2]) / x[1])[np.abs((F.t - x[2]) / x[1] - np.round((F.t - x[2]) / x[1])) < F.wid / 2]))))
    return o
def verdict(r):
    b=None
    for nm in 'ps':
        p=r.get(nm)
        if not p: continue
        z=p['F']/max(p['rmax'],1e-6); ph=abs(p['dph'])<=p['win']+.5*p['wid']; ph0=p['F']>=.9*p['Fall']; we=float(Q[r['id']]['w_e']) if r['id'] in Q else 10
        ok=p['nab']==0 and z>1.3 and (ph or ph0) and p['S']>0 and p['s2i'] is not None and p['s2i']<1.15 and p['npas']>=2; wok=abs(p['dw'])<max(30,3*we)
        c=dict(ok=ok,z=z,ph=ph,wok=wok,nm=nm,**{k:p[k] for k in('F','S','s2i','dw','dph','win','wid','rms','npas','P','T0','beam','r90')})
        if b is None or (ok and wok,ok,z)>(b['ok'] and b['wok'],b['ok'],b['z']): b=c
    return b

def bulk_tic(L):
    T={}
    for i in range(0,len(L),200):
        B=L[i:i+200]
        try: D=json.loads(get('https://mast.stsci.edu/api/v0/invoke',urllib.parse.urlencode(dict(request=json.dumps(dict(service='Mast.Tic.Crossmatch',data=dict(fields=[dict(name='ra',type='float'),dict(name='dec',type='float')],data=[dict(ra=float(x['ra']),dec=float(x['dec'])) for x in B]),params=dict(raColumn='ra',decColumn='dec',radius=.0015),format='json',pagesize=5000,page=1)))).encode(),4,300))['data']
        except Exception as e: print('TIC batch failed',i,repr(e)[:80],flush=True); continue
        ra=np.array([float(x['ra']) for x in B]); de=np.array([float(x['dec']) for x in B]); best={}
        for r in D:
            a,b=(r.get('MatchRA'),r.get('MatchDEC')) if r.get('MatchRA') is not None else (r.get('ra'),r.get('dec'))
            d=np.hypot((ra-a)*np.cos(np.radians(de)),de-b)*3600; j=int(np.argmin(d))
            if d[j]<5.5 and r.get('Tmag') and abs(r['Tmag']-float(B[j]['G']))<1.5 and (j not in best or d[j]<best[j][0]): best[j]=(d[j],str(r['MatchID']))
        for j,(d,t) in best.items(): T[B[j]['source_id']]=t
    return T
def files(B,T):
    inv={T[x['source_id']]:x['source_id'] for x in B if x['source_id'] in T}
    if not inv: return
    R=mast('Mast.Caom.Filtered',dict(columns='target_name,provenance_name,sequence_number,dataURL',filters=[dict(paramName='target_name',values=list(inv)),dict(paramName='dataproduct_type',values=['timeseries']),dict(paramName='obs_collection',values=['HLSP','TESS']),dict(paramName='provenance_name',values=['QLP','TESS-SPOC','SPOC'])]))
    for i in inv: PR[inv[i]]=[i,{}]
    for r in R:
        u=r.get('dataURL') or ''; s=r.get('sequence_number'); n=str(r['target_name']).replace('TIC','').strip()
        if u.endswith('.fits') and 'fast' not in u and s is not None and int(s)<130 and n in inv: PR[inv[n]][1].setdefault(str(int(s)),{})[r['provenance_name']]=u
if __name__=='__main__':
    fn=os.environ.get('DATA') or glob.glob('/cloud/input/**/ranked_full.csv',recursive=True)[0]; L=list(csv.DictReader(open(fn))); a,b=map(int,SHARD.split('/')); L=L[a::b][:NMAX]; Q={r['source_id']:r for r in L}
    fo=WORK+'/results.jsonl'; done=set()
    for f in glob.glob('/cloud/input/**/results*.jsonl',recursive=True)+[fo]:
        if os.path.exists(f): done|={json.loads(l)['id'] for l in open(f)}
    L=[r for r in L if r['source_id'] not in done]; print('START',len(L),flush=True); npass=nd=0
    with open(fo,'a') as g, cf.ThreadPoolExecutor(2) as ex:
        for c in range(0,len(L),200):
            if time.time()-T00>TMAX: print('time limit',flush=True); break
            C=L[c:c+200]; T=bulk_tic(C)
            for i in range(0,len(C),20):
                try: files(C[i:i+20],T)
                except Exception as e: print('files failed',c+i,repr(e)[:80],flush=True)
            J={ex.submit(one,v):v for v in C if v['source_id'] in PR}
            for j in cf.as_completed(J):
                k=J[j]['source_id']; p=f'{WORK}/data/lc/{k}.npz'
                try: r=j.result()
                except Exception as e: print('ERR',k,repr(e)[:80],flush=True); continue
                nd+=1; x=verdict(r); ok=bool(x and x['ok']); npass+=bool(ok and x['wok']); g.write(json.dumps(r)+'\n'); g.flush()
                if not ok and os.path.exists(p): os.remove(p)
            PR.clear(); print(c+len(C),'tested',nd,'pass',npass,round(time.time()-T00),'s',flush=True)
    print('RESULT tested',nd,'pass',npass,flush=True)
