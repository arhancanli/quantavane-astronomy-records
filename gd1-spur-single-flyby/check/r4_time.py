import sys; sys.argv=['x','log19','1','0']; exec(open('r4_chain.py').read().split("if __name__")[0]); from r3_modelA import A,auth
import time
for n,dt in((2000,.5),(1000,.5),(1000,1.),(1000,2.)):
    t=time.time(); 
    for _ in range(10): g,e,s=run(S,w,LOG,A,n,56.,10.,.05,dt)
    o,top=offs(g,e,np.array([-33.7,-33,-31.5])); print(n,dt,'%.4f s'%((time.time()-t)/10),o[2].round(3),o[3].round(3),round(top,2))
