"""Download the two I-band light curves of OGLE-BLG-ECL-139622 (OGLE-III 2001-2009, OGLE-IV 2010-2024) from the OGLE server.
Columns: HJD, I magnitude, error. Usage: python3 get_ogle.py"""
import os, time, urllib.request
here = os.path.dirname(os.path.abspath(__file__)); out = os.path.join(here, '..', 'data')
for phase in (3, 4):
    u = 'https://www.astrouw.edu.pl/ogle/ogle4/OCVS/blg/ecl/phot_ogle%d/I/OGLE-BLG-ECL-139622.dat' % phase
    b = urllib.request.urlopen(urllib.request.Request(u, headers={'User-Agent': 'python-client'}), timeout=60).read()
    open(os.path.join(out, 'ogle%d.dat' % phase), 'wb').write(b); print('OGLE phase', phase, len(b.splitlines()), 'points'); time.sleep(2)
