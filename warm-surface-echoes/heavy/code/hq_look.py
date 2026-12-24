# where does the Bayes factor of GW190521 come from: per detector, and as a function of remnant mass and spin
import sys,os; os.environ.update(NJ='500',CUTM='1'); sys.argv=['x']; F_=__file__.replace('hq_look','hq_claim'); src=open(F_).read().replace("__file__","'"+F_+"'").replace("if __name__=='__main__':","if False:"); exec(src)
W,S,t0,ok=series('GW190521'); s,fr,tab=samples('GW190521'); tm=float(np.median(s['geocent_time'])); H=[wave(s,j,fr,list(W),tab,tm) for j in range(len(s['mass_1']))]
Y0,t1=cutout(W,t0,tm); ph=np.exp(2j*np.pi*f*(PRE+tm-t1))
for dets in (['H1','L1','V1'],['L1'],['H1'],['V1'],['H1','L1']):
    LL=[]; TT=[]; 
    for j,h in enumerate(H):
        g={d:h[d] for d in dets}; e=Echo(g,S,s['final_mass'][j],s['final_spin'][j]); Y={d:Y0[d]*ph-np.where(band,h[d]/np.sqrt(S[d]),0) for d in dets}; l=e.L(Y); LL.append(l); TT.append(e.tau)
    LL=np.array(LL); TT=np.array(TT); L=lme(lme(LL,2),0); w=np.exp(lme(lme(LL,1),1)); near=(TT>1.2)&(TT<1.34); mx=LL[:,:,:].max(1)[near].max(); print('+'.join(dets),'B %.2f, best A %.2f, largest ln ratio at 1.20-1.34 s %.1f; weight of samples: spin>0.75 has B %.2f, spin<0.55 %.2f; Planck delay of the samples %.2f s (90%%: %.2f-%.2f)'%(np.exp(lme(L,0)),AG[L.argmax()],mx,w[s['final_spin']>.75].mean(),w[s['final_spin']<.55].mean(),*[np.percentile([dly(m,a,0.) for m,a in zip(s['final_mass'],s['final_spin'])],q) for q in(50,5,95)]))
print('RESULT look')
