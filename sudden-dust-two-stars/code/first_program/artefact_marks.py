"""Artefact marks (cc_flags) of the NEOWISE single exposures of the two stars, and whether marked exposures differ from clean ones.
A capital letter marks a source that is probably false, a small letter one that is real but may be disturbed (g: glint of a bright star outside the frame, h: halo of a bright star).
Reads the NEOWISE single-exposure table at IRSA; writes ../../data/artefact_marks.csv and adds its numbers to ../../data/numbers.json.   python3 artefact_marks.py"""
import urllib.request, urllib.parse, statistics, collections, csv, json, os
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', ''); N = json.load(open(D + 'numbers.json')); rows = []
med = lambda z: statistics.median(z) if z else None
for star, ra, dec, start in (('J085453', 133.72105, -41.44296, 2018.6), ('J195819', 299.58164, 37.85276, 2017.6)):
    u = 'https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query?' + urllib.parse.urlencode(dict(catalog='neowiser_p1bs_psd', spatial='cone', objstr='%f %f' % (ra, dec), radius=3, radunits='arcsec', outfmt=1, selcols='mjd,w1mpro,w2mpro,cc_flags,qual_frame'))
    L = [x for x in urllib.request.urlopen(u, timeout=200).read().decode().splitlines() if x and x[0] != '\\']; b = [k for k, ch in enumerate(L[0]) if ch == '|']; head = [x.strip() for x in L[0].strip('|').split('|')]; E = []; marks = collections.Counter()
    for x in L[4:]:
        v = {h: x[b[k]:b[k + 1]].strip() for k, h in enumerate(head)}
        if v['qual_frame'] in ('0', 'null', ''): continue
        f = lambda k: float(v[k]) if v[k] not in ('null', '') else None; t = 2000 + (float(v['mjd']) - 51544.5) / 365.25; marks[v['cc_flags']] += 1; E.append((t, f('w1mpro'), f('w2mpro'), v['cc_flags'] != '0000'))
    E.sort(key=lambda r: r[0]); V = [[E[0]]]
    for a, c in zip(E, E[1:]):
        if c[0] - a[0] > .2: V.append([])        # a gap of more than ten weeks starts a new half-year
        V[-1].append(c)
    for q in V:
        m = [med([r[j] for r in q if r[3] == w and r[j] is not None]) for j in (1, 2) for w in (False, True)]; rows.append([star, round(sum(r[0] for r in q) / len(q), 2), len(q), sum(r[3] for r in q)] + m)
    R = [r for r in rows if r[0] == star]; both = [r for r in R if r[5] is not None and r[7] is not None]; every = {r[1]: med([e[2] for e in q if e[2] is not None]) for r, q in zip(R, V)}
    peak = min(R, key=lambda r: r[6]); quiet = [r for r in R if r[1] < start]
    n = dict(exposures=sum(marks.values()), marked=sum(c for k, c in marks.items() if k != '0000'), marked_false=sum(c for k, c in marks.items() if k != k.lower()), marks=dict(marks), peak_exposures=peak[2], peak_marked=peak[3], rise_W2_all=med([every[r[1]] for r in quiet]) - every[peak[1]], rise_W2_clean=med([r[6] for r in quiet]) - peak[6])
    if star == 'J195819': n.update(largest_difference=max(abs(r[j] - r[j + 1]) for r in both for j in (4, 6)), peak_difference_W2=abs(peak[6] - peak[7]))
    N[star]['marks'] = n; print(star, n)
json.dump(N, open(D + 'numbers.json', 'w'), indent=1)
with open(D + 'artefact_marks.csv', 'w', newline='') as f:
    w = csv.writer(f, lineterminator='\n'); w.writerow(['star', 'year', 'n_exposures', 'n_marked', 'W1_clean_mag', 'W1_marked_mag', 'W2_clean_mag', 'W2_marked_mag']); w.writerows([['' if x is None else (round(x, 4) if isinstance(x, float) else x) for x in r] for r in rows])
