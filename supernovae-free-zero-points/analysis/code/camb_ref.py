# reference sound horizons from CAMB on a small grid; used once to calibrate the fast formulae of both programs
import camb,numpy as np,json,sys
rows=[]
for ob in (0.0216,0.0222,0.0228):
    for obc in (0.136,0.141,0.146):
        p=camb.set_params(H0=67.5,ombh2=ob,omch2=obc-ob,mnu=0.06,num_massive_neutrinos=1,nnu=3.044,TCMB=2.7255,omk=0,WantTransfer=False)
        r=camb.get_background(p); d=r.get_derived_params()
        rows.append([ob,obc,d['zstar'],d['rstar'],d['zdrag'],d['rdrag'],d['thetastar']])
chk=[]
for H0,w0,wa,ob,obc in ((67.5,-1,0,.0224,.141),(63.6,-.42,-1.75,.0222,.142),(67,-.8,-.7,.0225,.1405)):
    p=camb.CAMBparams(); p.set_cosmology(H0=H0,ombh2=ob,omch2=obc-ob,mnu=0.06,num_massive_neutrinos=1,nnu=3.044,TCMB=2.7255); p.set_dark_energy(w=w0,wa=wa,dark_energy_model='ppf')
    r=camb.get_background(p); d=r.get_derived_params(); z=[.02,.1,.3,.706,1.3,2.33]
    chk.append(dict(p=[H0,w0,wa,ob,obc],theta=d['thetastar'],rd=d['rdrag'],z=z,DM=[float(r.comoving_radial_distance(x)) for x in z],H=[float(r.hubble_parameter(x)) for x in z]))
json.dump(dict(rows=rows,chk=chk),open(sys.argv[1],'w'))
