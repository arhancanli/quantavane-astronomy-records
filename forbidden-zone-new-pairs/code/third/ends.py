# where the lighter mass ends in the smooth fit released by the authors of the claim, weighted by the 42 heavy pairs
# usage: python ends.py [make]   ("make" takes the upper ends from the fetched fit and stores them in data/heavy_ends.npz; without it the stored ones are used)
import os,sys,numpy as np
P=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))+'/'; W=os.environ.get('FZ_WORK',P+'work').rstrip('/')+'/'
z=np.load(P+'data/heavy_ln.npz'); G,S=(z[k].astype(float).sum(1) for k in('gap','pairing')); n=len(S)
if 'make' in sys.argv:
    import h5py; p=h5py.File(W+'fits/powerlaw2peak2_q_no231123_result.hdf5','r')['posterior']; e=np.asarray(p['mmax_m2'][:],float); np.savez_compressed(P+'data/heavy_ends.npz',upper_end=e[np.random.default_rng(7).permutation(len(e))[:n]].astype(np.float32))   # the same draws as in code/second/pop.py
e=np.load(P+'data/heavy_ends.npz')['upper_end']; assert len(e)==n; w=np.exp(S-S.max()); w/=w.sum(); lme=lambda x:float(x.max()+np.log(np.exp(x-x.max()).mean()))
print('draws %d; weight with the lighter mass that ends below 50 suns %.2f, goes on to 75 or more %.2f; zone against those that go on %+.2f; against all %+.2f'%(n,w[e<50].sum(),w[e>=75].sum(),lme(G)-lme(S[e>=75]),lme(G)-lme(S)))
