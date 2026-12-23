"""the edge of the second program without the two false systems and without the backward star. args: folder of the second program, folder of this script, output"""
import sys; W,O=sys.argv[2],sys.argv[3]; sys.argv=sys.argv[:2]; sys.path.insert(0,sys.argv[1])
src=open(W+'/edge_bootstrap.py').read().split("st=pick")[0].replace("O,WHICH,NB=sys.argv[2],sys.argv[3],int(sys.argv[4]);",""); exec(src)
F=['6433585551688015360','3237675505981334272']; o=open(O,'w')
for nm,k,fr in(('strict without the two false systems',pick(T,a_sig=8,strict=1)&(T['eo']<.9)&~np.isin(T['id'],F),1),('strict without these and the backward star',pick(T,a_sig=8,strict=1)&(T['eo']<.9)&~np.isin(T['id'],F+['5631957531114701056']),1),('no flag without the two false systems',pick(T,a_sig=8)&(T['eo']<.9)&~np.isin(T['id'],F),0)):
    J=np.where(k)[0]; r=fitpos(J,fr,[np.r_[a,-4.5,0,-1,0,0] for a in(-.06,0.,.04)]); l='%s;%d;%.4f'%(nm,len(J),r.x[0]); print(l,flush=True); o.write(l+'\n')
