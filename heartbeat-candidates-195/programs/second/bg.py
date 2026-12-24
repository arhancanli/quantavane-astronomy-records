"""runs the downloads as two threads inside the calling process (so there is only one process)"""
import csv, threading, queue, time, os, numpy as np, fetch
def start(nctl, blind=True, log='logs/fetch2.log'):
    V = list(csv.DictReader(open(fetch.R + '/blind.csv'))); q = queue.Queue(); L = open(fetch.R + '/' + log, 'a')
    for i in np.random.default_rng(20261223).permutation(100)[:nctl]: q.put(('c', V[i]))
    if blind:
        for r in V + V: q.put(('b', r))
        for i in np.random.default_rng(20261223).permutation(100)[nctl:30]: q.put(('c', V[i]))
    def work():
        while True:
            try: k, r = q.get_nowait()
            except queue.Empty: return
            try: a = fetch.control(r) if k == 'c' else fetch.star2(r['label'], float(r['ra']), float(r['dec']), float(r['G']), float(r['P']), float(r['tp_days_after_J2017p5_TCB']), f"{fetch.R}/lc/{r['label']}.npz")
            except Exception as e: a = 'FAIL ' + repr(e)[:100]
            if a != 'have': print(time.strftime('%H:%M:%S'), k, r['label'], a, file=L, flush=True)
    T = [threading.Thread(target=work, daemon=True) for _ in range(2)]; [t.start() for t in T]; return T
def orb(r): return dict(P=float(r['P']), P_e=float(r['P_e']), e=float(r['e']), e_e=float(r['e_e']), tp=float(r['tp_days_after_J2017p5_TCB']), tp_e=float(r['tp_e']), w=float(r['w_deg']), w_e=float(r['w_e']))
