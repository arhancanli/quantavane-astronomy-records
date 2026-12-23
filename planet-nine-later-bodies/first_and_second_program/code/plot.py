import sys; sys.argv=['x','none']; exec(open('code/main.py').read().split("if MODE=='sim':")[0]); import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig=plt.figure(figsize=(12.5,5.6)); ax=fig.add_subplot(121,projection='polar'); g=np.radians(np.linspace(7,118,60)); ax.fill_between(g,0,1000,color='#dbe7f3',label='published side (7 to 118 deg)')
def pt(n,**k): v,O=real(BY[n]); ax.plot([v[0]],[BY[n]['el'][0]],ls='',**k); return v[0]
for i,n in enumerate(OLD): pt(n,marker='o',ms=8,color='#1f4e79',label='11 bodies of the 2021 paper' if i==0 else None)
for i,n in enumerate(NEW):
    v=pt(n,marker='D',ms=8,color='#c0392b',label='8 new bodies, two or more oppositions' if i==0 else None); ax.annotate(n,(v,BY[n]['el'][0]),fontsize=7.5,xytext=(5,5),textcoords='offset points')
SA=[o['name'] for o in ALL if 150<o['el'][0]<1000 and o['el'][0]*(1-o['el'][1])>42 and o['arc']<=200 and o['name'][:4]=='2026']
for i,n in enumerate(SA): pt(n,marker='x',ms=6,color='#888',label='one opposition only, no weight' if i==0 else None)
ax.set_rmax(1050); ax.set_rticks([250,500,750,1000]); ax.tick_params(labelsize=8); ax.set_title('Direction of perihelion against barycentric semimajor axis (au)',fontsize=10); ax.legend(loc='lower center',bbox_to_anchor=(.5,-.27),fontsize=8,ncol=2)
b=fig.add_subplot(122); z=np.load('data/power8.npz'); e=np.arange(-5,9.1,.25); r=np.array([float(x) for l in open('logs/real.log') if l.startswith('MAIN') for x in (l.split()[3],l.split()[5])])
b.hist(np.clip(z['n2'],-5,9),bins=e,color='#c0392b',alpha=.55,label='artificial: no cluster'); b.hist(np.clip(z['p2'],-5,9),bins=e,color='#1f4e79',alpha=.45,label='artificial: cluster as published'); b.axvline(np.log10(r[1]),color='k',lw=2,label='real 8 bodies: 1 to %.0f'%(1/r[1])); b.axvline(-1,color='grey',ls=':'); b.axvline(1,color='grey',ls=':')
b.set_xlabel('log10 of the evidence factor for the published cluster (statistic 2)'); b.set_ylabel('artificial samples of 8 bodies (of 2,000)'); b.legend(fontsize=8,loc='upper right'); fig.tight_layout(); fig.savefig('plots/result.png',dpi=140)
