"""Read one star's rows from the Gaia DR4 bulk parquet files with HTTP range requests (no full download). usage: gaia_epoch.py TABLE_DIR SOURCE_ID [...]   e.g. Spectroscopy/RvsEpochParametersSingle
Needs pyarrow."""
import sys, os, io, re, time, urllib.request, json, pyarrow.parquet as pq, pyarrow as pa
B = 'https://gaia-dr4.eu-1.cdn77-storage.com/Gaia/gdr4/'; U = {'User-Agent': 'python-client'}
def get(u, rng=None, n=5):
    for k in range(n):
        try: return urllib.request.urlopen(urllib.request.Request(u, headers=dict(U, **({'Range': 'bytes=%d-%d' % rng} if rng else {}))), timeout=90).read()
        except Exception as e: err = e; time.sleep(3 * (k + 1))
    raise err
class RF(io.RawIOBase):
    def __init__(s, u, size): s.u, s.n, s.p, s.c, s.got = u, size, 0, {}, 0
    def seekable(s): return True
    def readable(s): return True
    def seek(s, o, w=0): s.p = o if w == 0 else s.p + o if w == 1 else s.n + o; return s.p
    def tell(s): return s.p
    def read(s, k=-1):
        k = s.n - s.p if k is None or k < 0 else min(k, s.n - s.p)
        if k <= 0: return b''
        for (a, b), d in s.c.items():
            if a <= s.p and s.p + k <= b: r = d[s.p - a:s.p - a + k]; s.p += k; return r
        a, b = s.p, min(s.n, s.p + max(k, 65536)); d = get(s.u, (a, b - 1)); s.c[(a, b)] = d; s.got += len(d); s.p += k; return d[:k]
def name(sid): h = int(sid) >> 35; return '0123456789AB'[h >> 24] + ''.join(str((h >> (2 * i)) & 3) for i in range(11, -1, -1))
F = {}
def files(tab):
    if tab not in F: F[tab] = [(re.search(r'region=([^/]+)/', l)[1], l.split()[0][2:], int(l.split()[1])) for l in get(B + tab + '/_data_file_sizes.txt').decode().splitlines() if 'region=' in l]
    return F[tab]
def rows(tab, sid, cols=None):
    sid = int(sid); n = name(sid); out = []; got = 0
    for reg, p, size in files(tab):
        if not n.startswith(reg): continue
        f = RF(B + tab + '/' + p, size); pf = pq.ParquetFile(pa.PythonFile(f, 'r')); md = pf.metadata; ci = pf.schema_arrow.names.index('source_id'); cs = next(i for i in range(md.num_columns) if md.row_group(0).column(i).path_in_schema == 'source_id')
        for g in range(md.num_row_groups):
            st = md.row_group(g).column(cs).statistics
            if st is None or st.min <= sid <= st.max:
                t = pf.read_row_group(g, columns=['source_id']); k = [i for i, x in enumerate(t.column(0).to_pylist()) if x == sid]
                if k: T = pf.read_row_group(g, columns=cols).take(k); out += T.to_pylist()
        got += f.got
    rows.mb = got / 1e6; return out
if __name__ == '__main__':
    for s in sys.argv[2:]:
        t = time.time(); r = rows(sys.argv[1], s); print(s, name(s), 'rows', len(r), '%.1f MB %.0f s' % (rows.mb, time.time() - t)); 
        if r: print({k: (v if not isinstance(v, list) else (len(v), v[:4])) for k, v in r[0].items()})
