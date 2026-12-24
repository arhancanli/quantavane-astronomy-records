# what does A=1 mean? energy and loudness of the echoes for GW190521 under different readings of equation (4)
import sys; sys.argv=['x']; src=open(__file__.replace('hq_units','hq_claim')).read().replace("__file__","'"+__file__.replace('hq_units','hq_claim')+"'").replace("if __name__=='__main__':","if False:"); exec(src)
W,S,t0,ok=series('GW190521'); s,fr,tab=samples('GW190521',j=60); tm=float(np.median(s['geocent_time'])); H=[wave(s,j,fr,list(W),tab,tm) for j in range(60)]; full=f>=10
def rd(M,a,v):
    w=2*np.pi*f*M*MT; q=np.sqrt(1-a*a); r=1+q; T_=q/r/4/np.pi; u=abs(w-a/r); return {'as written: exp(-|w-2OH|/2TH)':np.exp(-u/2/T_),'exp(-|w-2OH|/TH)':np.exp(-u/T_),'spin of a hole half as fast: OH instead of 2OH':np.exp(-abs(w-a/2/r)/2/T_),'mass not redshifted':np.exp(-abs(w/1.6-a/r)/2/T_)}[v]
for v in ('as written: exp(-|w-2OH|/2TH)','exp(-|w-2OH|/TH)','spin of a hole half as fast: OH instead of 2OH','mass not redshifted'):
    r=[]
    for j in range(60):
        R=rd(s['final_mass'][j],s['final_spin'][j],v); h=H[j]; e=lambda x,k:sum(np.sum(np.where(k,(abs(x[d]))**2*f**2,0)) for d in x); n=lambda x:np.sqrt(sum(4*np.sum((abs(x[d])**2/S[d])[band])/T for d in x)); K=R*np.sqrt(1+R*R); x={d:h[d]*K for d in h}; r.append((e(x,full)/e(h,full),n(x),n({d:h[d]*R for d in h}),n(h)))
    r=np.median(r,0); print('%-48s energy of two echoes at A=1.07: %.1f%% (claim 6.2, +10.1 -5.2) | loudness both %.1f, first %.1f, merger %.1f'%(v,100*1.07**2*r[0],r[1],r[2],r[3]))
print('RESULT units')
