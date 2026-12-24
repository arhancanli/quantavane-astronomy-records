"""K4 artificial skies, and (NOT frozen, looked at afterwards) what the finds of the old surveys imply for Rubin's ten years."""
exec(open('code/iso_answer.py').read().split("print('== Rubin')")[0].replace('print(','(lambda *a,**k:None)('))
rng=np.random.default_rng(3); T=o['pre']+o['post']; print('K4 artificial skies: 1I-like density put in, median density got back, share of skies whose 68 and 95 percent ranges hold the truth')
for n in (.02,.1,.3,1.):
    k=rng.poisson(n*T,4000); r68=np.array([gar(int(x),.683) for x in range(60)])/T; r95=np.array([gar(int(x),.95) for x in range(60)])/T; print('  %.2f -> mean %.3f; %.2f, %.2f'%(n,k.mean()/T,np.mean((r68[k,0]<=n)&(n<=r68[k,1])),np.mean((r95[k,0]<=n)&(n<=r95[k,1]))))
print('size law laid over 2010.5-2026.98: density n(Hr<=22) from 1 inert find [95%], from 3 finds of any kind [95%], and Rubin ten years with the printed 514n...58.6n')
D={2.5:514,2.8:244,3.:168,3.5:87.1,4.:58.6}
for q in D:
    E=(fold(Hg,post,q)+fold(Hg,pre,q))/.1; Ep=fold(Hg,pre,q)/.1; a=[1/E]+[z/E for z in gar(1,.95)]; b=[3/E]+[z/E for z in gar(3,.95)]; print('  q %.1f: %.4f [%.4f-%.3f] -> Rubin %.1f [%.2f-%.1f]; three: %.4f [%.4f-%.3f] -> Rubin %.1f [%.1f-%.1f]; (from 1I alone up to Oct 2017 %.3f)'%(q,*a,*[D[q]*x for x in a],*b,*[D[q]*x for x in b],1/Ep))
print("same test with the volume law PRINTED by Do et al. (Pan-STARRS 1 alone, x = size against 1I, H 22.1 at x=1), n(H<=22)=0.1: finds a year, finds in 9.18 years since 1I")
x=np.exp(np.linspace(np.log(.05),np.log(10**((22.1-5)/5)),20000)); V=4*x**4.5*(1+x**1.67)**-1.5
for q in D: g=q-1; n0=.1*10**((q-1)/5*(22.1-22.)); e=np.trapezoid(n0*g*x**(-g)*V,np.log(x)); print('  q %.1f: %.2f a year, %.1f since 1I, chance of none %.1g, of two or fewer %.1g'%(q,e,9.18*e,np.exp(-9.18*e),poisson.cdf(2,9.18*e)))
