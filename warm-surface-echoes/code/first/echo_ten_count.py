"""How many of the 4000 artificial catalogues of the ten loudest events lie as low as the data, sign +, 10^30 Planck lengths (the case in which the programs differ most). python echo_ten_count.py"""
import os,numpy as np
from importlib import util
_p=os.path.join(os.path.dirname(os.path.abspath(__file__)),'echo_map_sum.py'); _s=util.spec_from_file_location('ems',_p); S=util.module_from_spec(_s); _s.loader.exec_module(S)
T='GW250114_082203 GW240920_124024 GW230814_230901 GW250207_115645 GW231226_101520 GW241127_061008 GW240621_195059 GW240615_113620 GW250813_021200 GW241225_082815'.split(); i=int(np.argmin(abs(S.KG-30))); t=S.stack('int+',T)[i,0]; o=sum(np.load(S.W+f'sealed/{n}.npz')['int+'][i,0] for n in T); print('catalogues without echo as low as the data: %d of %d'%((t<=o).sum(),len(t))); print('RESULT ten count')
