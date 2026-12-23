import os as _os; ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
import sys; sys.path.insert(0,ROOT+'A')
from life_rz import openzip
f,z=openzip('15685551','Zenodo_transmission-spectrum-and-retrievals_Luque2025.zip',2924263800)
import os
for i in z.infolist():
    if '__MACOSX' in i.filename: continue
    if ('transmission_spectra/' in i.filename and i.filename.endswith('.csv') and 'ECF' not in i.filename) or i.filename.lower().endswith(('readme.md','readme.txt','readme')) :
        d=z.read(i); o='data/luque_'+os.path.basename(i.filename); open(o,'wb').write(d); print(o,len(d))
