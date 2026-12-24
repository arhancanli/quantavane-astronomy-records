import sys; B=sys.argv[1]; sys.argv=['x','2500']; sys.path.insert(0,'code'); import iso_core as c
cal=dict(PS1a=.59,PS1=.59,PS2=.59,G96a=2.26,G96=2.26,V703=2.26,ATN=.70,ATS=.70,ZTF=.20)
for s in c.S: c.S[s]['p']*=cal[s]
exec(open('code/iso_neo.py').read())
