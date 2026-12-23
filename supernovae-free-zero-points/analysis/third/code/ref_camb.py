# own CAMB reference points (other parameters than those of the first program) for z*, r*, rd and for full distance checks
import camb,json,sys,numpy as np
g=np.random.default_rng(7); rows=[]; chk=[]
def run(ob,obc,H0,w0,wa):
    p=camb.CAMBparams(); p.set_cosmology(H0=H0,ombh2=ob,omch2=obc-ob,mnu=0.06,num_massive_neutrinos=1,nnu=3.044,TCMB=2.7255); p.set_dark_energy(w=w0,wa=wa,dark_energy_model='ppf'); r=camb.get_background(p); return r,r.get_derived_params()
for k in range(24):
    ob=g.uniform(.0218,.0229); obc=g.uniform(.134,.149); r,d=run(ob,obc,68.,-1,0); rows.append([ob,obc,d['zstar'],d['rstar'],d['zdrag'],d['rdrag']])
Z=[.01,.03,.1,.3,.51,.706,.934,1.1,1.321,2.33]
for a in ((.0224,.141,68.4,-1,0),(.0222,.142,63.7,-.42,-1.75),(.0225,.1405,66.9,-.84,-.54),(.0224,.1412,60.,.2,-2.9),(.0223,.1416,72.,-1.3,.6)):
    r,d=run(*a); chk.append(dict(p=a,theta=d['thetastar'],rd=d['rdrag'],DM=[float(r.comoving_radial_distance(z)) for z in Z],H=[float(r.hubble_parameter(z)) for z in Z]))
json.dump(dict(rows=rows,Z=Z,chk=chk),open(sys.argv[1],'w'))
