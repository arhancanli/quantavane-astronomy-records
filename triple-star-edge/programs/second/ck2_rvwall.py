import sys; sys.argv=[sys.argv[0],sys.argv[1],'none']; sys.path.insert(0,sys.argv[1])
src=open(sys.argv[1]+'/ck2_rvtest.py').read().split("if __name__")[0]; exec(src)
x=np.log10(T['R']/MA01(T['eo'],T['ei'],T['q'])); k=pick(T); c=0
for j in np.argsort(x):
    i=T['id'][j]
    if x[j]>.06: break
    if not k[j] or i not in RV: continue
    v=clean(RV[i]); 
    if len(v)<15: print(i,'x %.3f'%x[j],'few visits',len(v)); continue
    z=test(v[:,0]-2739.375,v[:,1],v[:,2],draws(j,60)); g=np.degrees(np.arccos(np.clip(1,-1,1))); tl=T['J1'][j] if z[4]<0 else T['J2'][j]
    print('%s P %.1f %.1f e %.2f x %.3f strict %d n %d | Ao %.2f+-%.2f Ai %.2f+-%.2f | D %.0f tilt %s | inner seen at %.1f sigma'%(i,T['Pi'][j],T['Po'][j],T['eo'][j],x[j],T['strict'][j],z[6],z[0],z[2],z[1],z[3],z[4],('%.0f'%tl if abs(z[4])>=4 else 'open'),abs(z[1]/z[3])))
