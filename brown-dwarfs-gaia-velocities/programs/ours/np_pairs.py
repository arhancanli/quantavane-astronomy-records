# referee: how large may the chance of a twin be, from REAL pairs only (Kounkel 2021, full orbits), without the lane's Gaussian formula
import json,csv,pickle,math,collections
import numpy as np
from npc_vel import *
def tsv(f,cols):
    H=None
    for l in open(f):
        if l[0]=='#' or not l.strip(): continue
        a=[x.strip() for x in l.rstrip('\n').split('\t')]
        if H is None: H=a; ix=[H.index(c) for c in cols]; continue
        if a[0].isdigit(): yield [a[i] if i<len(a) else '' for i in ix]
# wid.pkl is a local file written by this lane (np_width.py), no foreign pickle
W=pickle.load(open(D+'wid.pkl','rb'))
K={}
for a in tsv(D+'rv/k21_table1.tsv',['ID','SBn','Per','T0','e','omega','RVel','K1','K2']):
    if a[1]=='2' and a[2] and a[7] and a[8]: K[a[0]]=[F(x) for x in a[2:]]
R3=collections.defaultdict(list)
for a in tsv(D+'rv/k21_table3.tsv',['ID','HJD','RVel1','RVel2']):
    if a[0] in K and a[2] and a[3]: R3[a[0]].append((F(a[1]),F(a[2]),F(a[3])))
def pair(o,t):
    P,T0,e,w,g,k1,k2=o; e=0. if not e==e else min(max(e,0),.95); w=0. if not w==w else math.radians(w); E=kep(2*np.pi*(t-T0)/P,e); nu=2*np.arctan2(math.sqrt(1+e)*np.sin(E/2),math.sqrt(1-e)*np.cos(E/2)); c=np.cos(nu+w)+e*math.cos(w); return g+k1*c,g-k2*c
