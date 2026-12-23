"""second program, FROZEN code of recheck/ (fetch, bg, hb3, rule unchanged), on a new blind list. Verdict step as in recheck/finalize.py (passages counted by seen())"""
import sys, os, time, csv, json; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import numpy as np, hb3 as hb, bg, rule; from bg import orb
import threading, queue
def dl():  # downloads only, same fetch.star2 as before, without the control stars of the first run
    q = queue.Queue(); L = open(bg.fetch.R + '/logs/fetch2.log', 'a'); [q.put(r) for r in list(csv.DictReader(open(bg.fetch.R + '/blind.csv'))) * 2]
    def work():
        while True:
            try: r = q.get_nowait()
            except queue.Empty: return
            try: a = bg.fetch.star2(r['label'], float(r['ra']), float(r['dec']), float(r['G']), float(r['P']), float(r['tp_days_after_J2017p5_TCB']), f"{bg.fetch.R}/lc/{r['label']}.npz")
            except Exception as e: a = 'FAIL ' + repr(e)[:100]
            if a != 'have': print(time.strftime('%H:%M:%S'), r['label'], a, file=L, flush=True)
    [threading.Thread(target=work, daemon=True).start() for _ in range(2)]
R = bg.fetch.R; T0 = hb.T0; V = list(csv.DictReader(open(R + '/blind.csv'))); dl(); t00 = time.time()
s0 = open(os.path.dirname(R) + '/recheck/finalize.py').read(); exec(s0[s0.index('def seen('):s0.index('C = collections')])
OUT = R + '/result.jsonl'; done = {json.loads(l)['label'] for l in open(OUT)} if os.path.exists(OUT) else set(); miss = {}
while time.time() - t00 < 4 * 3600:
    todo = [r for r in V if r['label'] not in done]; n = 0
    if not todo: break
    for r in todo:
        l = r['label']; f = f'{R}/lc/{l}.npz'
        if not os.path.exists(f): continue
        D = []
        for kind in 'cs':
            X, m = hb.read(f, kind); d = hb.analyse(X, orb(r), nper=100, seed=int(l[1:]), full=True); np.savez_compressed(f'{R}/res3/{l}_{kind}.npz', **{k: v for k, v in d.items() if k[0] == '_'}); d = {k: v for k, v in d.items() if k[0] != '_'}; d.update(label=l, kind=kind, used=m['used'], nsec=m['nsec']); d.update(passages=seen(l, kind, r, d)); json.dump(d, open(f'{R}/res3/{l}_{kind}.json', 'w'), default=float); D.append(d)
        v = rule.combine(*D); d = D[v[2] == 's']; o = dict(label=l, verdict=v[0], note=v[1], flux=v[2], off=d.get('off'), any_off=d.get('any_off'), dw=d.get('dw'), amp=d.get('amp'), z=d.get('z'), ecl=len(d.get('ecl', []))); open(OUT, 'a').write(json.dumps(o, default=float) + '\n'); done.add(l); n += 1; print(time.strftime('%H:%M:%S'), l, 'done', len(done), flush=True)
    if not n: time.sleep(20)
print('RESULT done', len(done), 'of', len(V), time.strftime('%H:%M:%S'), flush=True)
