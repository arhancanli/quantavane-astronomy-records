"""larger pictures of doubtful panels: every passage on its own line, one below the other, median at the bottom. Reads the key itself and prints nothing of it."""
import sys,re; src=open(__file__.replace('zoom3','look3')).read().split("rng=np.random")[0]; exec(src.replace("__file__","'"+__file__+"'"))
key=json.load(open(W+'key3.json')); P=[int(x) for x in sys.argv[1].split(',')]; NP=15
for a in range(0,len(P),NP):
    fig,ax=plt.subplots(3,5,figsize=(19,14.5)); [x.axis('off') for x in ax.flat]
    for q,n in zip(ax.flat,P[a:a+NP]):
        k,i,sh=key[str(n)]; r=SC[i] if k=='scr' else R[i]; v=S.verdict(r); q.axis('on'); z=np.load(H+f"data/lc/{i}.npz"); t,y,sec=z['t'],z[v['nm']].astype(float),z['sec']; cut=np.r_[0,np.nonzero((np.diff(t)>.6)|(np.diff(sec)!=0))[0]+1,len(t)]; X=[]
        for c,d in zip(cut[:-1],cut[1:]):
            if t[d-1]-t[c]<1.5: continue
            g=(t[c:d]>t[c]+.15)&(t[c:d]<t[d-1]-.1); tt,yy=t[c:d][g],y[c:d][g]; w=np.ones(len(tt),bool)
            for _ in range(3): p=np.polyfit(tt[w]-tt[0],yy[w],1); e=yy-np.polyval(p,tt-tt[0]); w=np.abs(e)<5*1.4826*np.median(np.abs(e))+1e-9
            X.append(np.c_[tt,e])
        X=np.concatenate(X); x=(X[:,0]-v['T0']-sh*v['P'])/v['P']; cy=np.floor(x+.5); ph=x-cy; b=np.linspace(-.5,.5,41); M=[]
        for u in np.unique(cy):
            g=cy==u; d=np.digitize(ph[g],b)-1; yy=X[g,1]*1e3; M.append(np.array([np.median(yy[d==j]) if (d==j).sum()>=1 else np.nan for j in range(40)]))
        M=np.array(M); M=M-np.nanmedian(M,1)[:,None]; md=np.nanmedian(M,0); s=np.nanpercentile(np.abs(M),90)*1.6
        for m,u in enumerate(M): q.plot(b[:-1]+.0125,np.clip(u,-1.2*s,1.2*s)-m*s,'-',lw=.9,c=plt.cm.tab10(m%10))
        q.plot(b[:-1]+.0125,np.clip(md,-2*s,2*s)*1.5-(len(M)+1.5)*s,'k-',lw=2); q.axvline(0,c='b',lw=.5,ls=':'); q.set_xlim(-.5,.5); q.set_title(f'{n}  ({len(M)})  line step {s:.2f} ppt',fontsize=9,pad=2); q.set_yticks([])
    plt.tight_layout(pad=.4); plt.savefig(W+f'zoom{a//NP+1}.png',dpi=76); plt.close()
print('RESULT zoom3',len(P))
