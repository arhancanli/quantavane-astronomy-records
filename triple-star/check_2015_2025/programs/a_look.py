import sys; sys.path.insert(0,'.'); from r2load import *; from collections import Counter
S={n:load(n) for n in('star','comp0','comp1','comp2','comp3')}
for n,s in S.items():
    print(n,'rows',s['n'],'used',len(s['t']),'t %.1f..%.1f'%(s['t'].min(),s['t'].max()),'dup img',len(s['img'])-len(set(s['img'])),'dup t',len(s['t'])-len(np.unique(s['t'])),'bands',dict(Counter(s['b'])),'detected<',)
s=S['star']
for c in sorted(set(zip(s['cam'],s['b'],s['fld']))):
    j=(s['cam']==c[0])&(s['b']==c[1])&(s['fld']==c[2]); m=np.median(s['f'][j]); print(c,j.sum(),'t %.0f-%.0f'%(s['t'][j].min(),s['t'][j].max()),'median %.2f scatter %.3f err %.3f'%(m,1.4826*np.median(abs(s['f'][j]/m-1)),np.median(s['e'][j]/m)))
print('quality',Counter(s['q']).most_common(8))
for n in('comp0','comp1','comp2','comp3'): print(n,'shared frames',len(set(s['img'])&set(S[n]['img'])),'time equal on shared:',max(abs(dict(zip(S[n]['img'],S[n]['t']))[i]-t) for i,t in zip(s['img'],s['t']) if i in set(S[n]['img'])) if n=='comp0' else '')
