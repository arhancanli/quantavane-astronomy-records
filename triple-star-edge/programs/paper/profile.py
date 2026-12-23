"""chi2 of the raw positions when the inclination of the inner orbit is held (star 5631957531114701056). args: folder of the second program, work folder"""
import sys,json; W=sys.argv[2]; sys.argv=[sys.argv[0],sys.argv[1],'5631957531114701056']
src=open(sys.argv[1]+'/ck2_prof.py').read().split("if __name__")[0]; exec(src); SJ=0; F={}
b=fit(); F['free']=2*b.cost; F['i_free']=float(np.degrees(np.arccos(b.x[10]))); F['n']=int(len(t)); io=float(T['io'][j]); F['i_out']=io
o=x0.copy()
# smallest inner inclination that allows a tilt below 90 degrees, whatever the nodes: |i_out - i_in| < 90
F['i_needed']=io-90
def fitc(a):
    best=None
    for do in(0,1.2,-1.2,2.4):
        y=b.x.copy(); y[12]+=do; y[13]+=do; y[10]=np.cos(R(a)); r=least_squares(lambda x:res(x,ci=np.cos(R(a))),y,x_scale=sc,max_nfev=80,bounds=([900,0,0,-1,-10,-20,-20,140,0,0,-1,-10,-20,-20],[1300,.95,10,1,10,20,20,158,.95,5,1,10,20,20]))
        if best is None or r.cost<best.cost: best=r
    return best
for a in(20,F['i_needed'],75,90,120,io):
    r=fitc(a); F['%.1f'%a]=2*r.cost; print('i_in %.1f chi2 %.1f more %.1f'%(a,2*r.cost,2*r.cost-F['free']))
print('free chi2 %.1f at %.1f, i_out %.1f, needed %.1f'%(F['free'],F['i_free'],io,F['i_needed'])); json.dump(F,open(W+'/profile.json','w'),indent=1)
