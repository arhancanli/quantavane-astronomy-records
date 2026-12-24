// share_fit.c: which share of the ordinary matter is diffuse gas, from dispersion and redshift of radio bursts (random walk, exact sums)
// gas form 1: p(D) = A D^-3 exp(-(D^-3-C0)^2/(18 s^2)), s = F z^-0.5, D = cosmic dispersion / (share g(z)), mean of D = 1 (Macquart et al. 2020)
// gas form 2: two log-normal parts, between the halos and in halos, widths and correlation from a simulation table;
//             phys=1: means tied to share g(z) at every redshift; phys=0: means scaled as printed in Connor et al. 2025
// input line: name telescope z dispersion MilkyWayDisc limit g(z) [five numbers of the simulation at z, only for form 2]
// usage: share_fit LIST walk STEPS key=value ...      one fit
//        share_fit LIST fixed 0 key=value ...         place of every burst in a given model
//        share_fit LIST batch STEPS samples=FILE ...  one fit per line of FILE (each line: one dispersion per burst)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define NB 200
#define ND 480
#define DS 0.025
#define NS 160
#ifndef NT
#define NT 161
#endif
static double T1[NS][ND+1],C1[NS][ND+1],lsA=-3.2,lsB=2.4; // ln sigma range
static int n; static char nm[NB][32],tel[NB][12]; static double z[NB],dm[NB],ism[NB],mx[NB],g[NB],tp[NB][5];
static double tn[NT],wn[NT],gn[7]={-2.6519613568,-1.6735516288,-0.8162878829,0,0.8162878829,1.6735516288,2.6519613568},gw[7]={9.71781245e-4,5.45155828e-2,4.25607253e-1,8.10264618e-1,4.25607253e-1,5.45155828e-2,9.71781245e-4};
static int model=1,phys=1,nonoise=0,sel=0; static double bI=.827,bX=.138,s0=15,hmin=0,hmax=80,h0=30,hs=15,amin=0,amax=0,Fmin=.05,Fmax=1.0,fdtop=1.6;
static unsigned long long S=88172645463325252ULL; static double U(){S^=S<<13;S^=S>>7;S^=S<<17;return (S>>11)*(1.0/9007199254740992.0);} static double N(){return sqrt(-2*log(U()+1e-300))*cos(2*M_PI*U());}
static double shape(double D,double s,double C){double q=1/(D*D*D)-C; return exp(-q*q/(18*s*s))/(D*D*D);}
static void rowfor(double s,double*p,double*c){ // solve C0 so that <D>=1 by bisection
  double lo=-60*(1+s*3),hi=8,m0=0,m1=0; for(int it=0;it<70;it++){double C=.5*(lo+hi);m0=m1=0;double L0=log(.02),L1=log(3000.),d=(L1-L0)/3000;double mxl=-1e300;static double e[3001];
    for(int i=0;i<=3000;i++){double D=exp(L0+i*d),q=1/(D*D*D)-C;e[i]=-q*q/(18*s*s);if(e[i]>mxl)mxl=e[i];}
    for(int i=0;i<=3000;i++){double D=exp(L0+i*d),w=exp(e[i]-mxl)/(D*D*D)*D;m0+=w;m1+=w*D;} if(m1/m0>1)lo=C;else hi=C;}
  double C=.5*(lo+hi),mxl=-1e300;static double l[ND+1]; for(int j=1;j<=ND;j++){double D=j*DS,q=1/(D*D*D)-C;l[j]=-q*q/(18*s*s);if(l[j]>mxl)mxl=l[j];}
  p[0]=0;for(int j=1;j<=ND;j++){double D=j*DS;p[j]=exp(l[j]-mxl)/(D*D*D);} c[0]=0;for(int j=1;j<=ND;j++)c[j]=c[j-1]+.5*(p[j]+p[j-1])*DS; for(int j=0;j<=ND;j++){p[j]/=c[ND];} {double cN=c[ND];for(int j=0;j<=ND;j++)c[j]/=cN;} }
static double P[NB][ND+1],Q[NB][ND+1],sc[NB]; static double meanD[NB];
static void gas(const double*th){ // fills P (density per unit DM), Q (cdf), sc (grid step)
  for(int i=0;i<n;i++){
    if(model==1){double s=th[1]/sqrt(z[i]),x=(log(s)-lsA)/(lsB-lsA)*(NS-1);if(x<0)x=0;if(x>NS-1.001)x=NS-1.001;int k=(int)x;double f=x-k;sc[i]=th[0]*g[i]*DS;for(int j=0;j<=ND;j++){P[i][j]=((1-f)*T1[k][j]+f*T1[k+1][j])/(th[0]*g[i]);Q[i][j]=(1-f)*C1[k][j]+f*C1[k+1][j];}}
    else{double fX=th[0]*th[1],fI=th[0]*(1-th[1]);double mX=tp[i][0],mI=tp[i][1],sX=tp[i][2],sI=tp[i][3],r=tp[i][4];
      if(phys){mX=log(fX*g[i])-sX*sX/2;mI=log(fI*g[i])-sI*sI/2;}else{mX+=log(fX/bX);mI+=log(fI/bI);}
      sc[i]=1.1*g[i]*DS; if(z[i]<.08)sc[i]*=2; double sq=sI*sqrt(1-r*r); for(int j=0;j<=ND;j++)P[i][j]=0;
      for(int k=0;k<61;k++){double t=-4.8+.16*k,w=exp(-t*t/2)*.16/sqrt(2*M_PI)/(sq*sqrt(2*M_PI)),X=exp(mX+sX*t),m=mI+r*sI*t;int j0=(int)(X/sc[i])+1; for(int j=j0;j<=ND;j++){double y=j*sc[i]-X+1e-9,q=(log(y)-m)/sq;P[i][j]+=w*exp(-q*q/2)/y;}}
      Q[i][0]=0;for(int j=1;j<=ND;j++)Q[i][j]=Q[i][j-1]+.5*(P[i][j]+P[i][j-1])*sc[i]; }}}
static inline double ip(const double*a,double x,double s,double out){x/=s;if(x<=0)return 0;if(x>=ND)return out;int k=(int)x;double f=x-k;return a[k]*(1-f)+a[k+1]*f;}
static double eff(double D,const char*t){ // weight of a burst with observed dispersion D: 1 ms burst smeared in a channel and a sample, counts as fluence^-1.5
  double k=t[0]=='C'?.94:t[0]=='A'?6.0:t[0]=='D'?.74:t[0]=='M'?2.2:1.0; double w0=1.4,w=sqrt(w0*w0+k*k*D*D*1e-6); return pow(w/w0,-.75);}
static double one(int i,const double*th,double*u){ // th: fd, F or halo fraction, mu, sig, halo MW, a
  double D=dm[i]-ism[i]-th[4],M=mx[i]-(nonoise?0:ism[i]+th[4]),s=nonoise?0:sqrt(.01*ism[i]*ism[i]+s0*s0),e=pow(1+z[i],th[5]-1),p=0,c=0,nn=0;double H[NT];for(int k=0;k<NT;k++)H[k]=exp(th[2]+th[3]*tn[k])*e;
  for(int q=0;q<7;q++){if(nonoise&&q!=3)continue;double w=nonoise?1:gw[q]/1.7724538509,d=D+s*1.41421356237*gn[q];for(int k=0;k<NT;k++){p+=w*wn[k]*ip(P[i],d-H[k],sc[i],0);if(u)c+=w*wn[k]*ip(Q[i],d-H[k],sc[i],1);}}
  if(sel){double st=20;for(double x=st/2;x<M;x+=st){double f=0;for(int k=0;k<NT;k+=2)f+=2*wn[k]*(ip(Q[i],x+st/2-H[k],sc[i],1)-ip(Q[i],x-st/2-H[k],sc[i],1));nn+=f*eff(x+ism[i]+th[4],tel[i]);}p*=eff(dm[i],tel[i]);}
  else for(int k=0;k<NT;k++)nn+=wn[k]*ip(Q[i],M-H[k],sc[i],1); if(u)*u=c/nn; return p/nn;}
static double lp(const double*t){ if(t[0]<=.1||t[0]>fdtop||t[1]<Fmin||t[1]>Fmax||t[2]<0||t[2]>7||t[3]<.1||t[3]>3||t[4]<hmin||t[4]>hmax||t[5]<amin||t[5]>amax)return -1e300;
  gas(t);double L=hs>0?-.5*(t[4]-h0)*(t[4]-h0)/hs/hs:0;for(int i=0;i<n;i++){double p=one(i,t,0);if(!(p>1e-12))p=1e-12;L+=log(p);}return L;}
static int cmp(const void*a,const void*b){double x=*(double*)a-*(double*)b;return (x>0)-(x<0);}
int main(int c,char**v){ // file mode steps | key=value ...
  FILE*f=fopen(v[1],"r");char L[400];while(fgets(L,400,f)){if(L[0]=='#')continue;if(sscanf(L,"%31s %11s %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf",nm[n],tel[n],&z[n],&dm[n],&ism[n],&mx[n],&g[n],&tp[n][0],&tp[n][1],&tp[n][2],&tp[n][3],&tp[n][4])>=7)n++;}fclose(f);
  int steps=atoi(v[3]),batch=!strcmp(v[2],"batch");char sfile[500]="";double t0[6]={.93,.3,4.7,.7,30,0},fix[6]={0,0,0,0,0,0};
  for(int i=4;i<c;i++){char*k=v[i],*e=strchr(k,'=');double x=atof(e+1);*e=0; if(!strcmp(k,"samples"))strncpy(sfile,e+1,499);
    #define K(a,b) if(!strcmp(k,a)){b=x;}
    K("model",model)K("phys",phys)K("nonoise",nonoise)K("sel",sel)K("s0",s0)K("hs",hs)K("h0",h0)K("amax",amax)K("amin",amin)K("Fmin",Fmin)K("Fmax",Fmax)K("fdtop",fdtop)K("seed",S)K("hmax",hmax)K("hmin",hmin)
    if(!strcmp(k,"share")){t0[0]=x;fix[0]=1;}if(!strcmp(k,"F")){t0[1]=x;fix[1]=1;}if(!strcmp(k,"mu")){t0[2]=x;fix[2]=1;}if(!strcmp(k,"sig")){t0[3]=x;fix[3]=1;}if(!strcmp(k,"h")){t0[4]=x;fix[4]=1;hs=0;hmin=x-1;hmax=x+1;}if(!strcmp(k,"a")){t0[5]=x;fix[5]=1;amin=x-1;amax=x+1;}}
  if(S<1000)S=S*2654435761ULL+88172645463325252ULL;
  if(amax==0&&amin==0)fix[5]=1; if(amax>0&&!fix[5])t0[5]=.5*(amin+amax); if(model==2&&!fix[1]){t0[1]=.2;Fmin=.01;Fmax=.6;}
  double sw=0;for(int k=0;k<NT;k++){tn[k]=-5+10.*k/(NT-1);wn[k]=exp(-tn[k]*tn[k]/2);sw+=wn[k];}for(int k=0;k<NT;k++)wn[k]/=sw;
  if(model==1)for(int k=0;k<NS;k++)rowfor(exp(lsA+(lsB-lsA)*k/(NS-1)),T1[k],C1[k]);
  if(!strcmp(v[2],"fixed")){gas(t0);double s=0;for(int i=0;i<n;i++){double u,p=one(i,t0,&u);s+=log(p);double m=0;for(int j=0;j<=ND;j++)m+=j*sc[i]*P[i][j]*sc[i];printf("%s %s %.4f %.5f %.6e %.3f\n",nm[i],tel[i],z[i],u,p,m/g[i]);}printf("# n %d lnL %.3f\n",n,s);return 0;}
  // Metropolis with learned covariance; best start by a short walk
  int fr[6],nf=0,ks=0;FILE*fb=batch?fopen(sfile,"r"):0; if(batch&&!fb){printf("no sample file\n");return 1;}
  again: if(batch){for(int i=0;i<n;i++)if(fscanf(fb,"%lf",&dm[i])!=1){printf("RESULT batch done %d samples\n",ks);return 0;} ks++;} nf=0;for(int i=0;i<6;i++)if(!fix[i])fr[nf++]=i; static double(*out)[7]=0; double st[6]={.06,.05,.25,.15,8,.3},x[6],y[6],Lx,Cm[6][6]={{0}},me[6]={0},Ch[6][6]={{0}};memcpy(x,t0,48);Lx=lp(x);int burn=steps/3,na=0,cnt=0,ns=0;if(!out)out=malloc(sizeof(double)*7*steps);double best=-1e300,bx[6];
  for(int i=0;i<nf;i++)Ch[i][i]=st[fr[i]]*.6;
  for(int it=0;it<steps+burn;it++){double r[6];for(int i=0;i<nf;i++)r[i]=N();memcpy(y,x,48);double b=U()<.1?.15:1;for(int i=0;i<nf;i++){double q=0;for(int j=0;j<=i;j++)q+=Ch[i][j]*r[j];y[fr[i]]+=b*q;}double Ly=lp(y);if(log(U()+1e-300)<Ly-Lx){memcpy(x,y,48);Lx=Ly;if(it>=burn)na++;}
    if(Lx>best){best=Lx;memcpy(bx,x,48);} if(it<burn&&it>burn/6){cnt++;double d[6];for(int i=0;i<nf;i++){d[i]=x[fr[i]]-me[i];me[i]+=d[i]/cnt;}for(int i=0;i<nf;i++)for(int j=0;j<nf;j++)Cm[i][j]+=d[i]*(x[fr[j]]-me[j]);
      if(cnt%200==0){double s=2.1/sqrt(nf);for(int i=0;i<nf;i++)for(int j=0;j<=i;j++){double q=Cm[i][j]/cnt*s*s+(i==j?1e-7:0);for(int k=0;k<j;k++)q-=Ch[i][k]*Ch[j][k];Ch[i][j]=i==j?sqrt(q>1e-9?q:1e-9):q/Ch[j][j];}}}
    if(it>=burn){memcpy(out[ns],x,48);out[ns][6]=Lx;ns++;}}
  if(batch){double*w=malloc(8*ns);for(int k=0;k<ns;k++)w[k]=out[k][0];qsort(w,ns,8,cmp);printf("%d %.4f %.4f %.4f %.4f %.2f\n",ks,w[ns/2],w[(int)(.16*ns)],w[(int)(.84*ns)],w[(int)(.05*ns)],(double)na/ns);fflush(stdout);free(w);goto again;}
  const char*lab[6]={"share",model==1?"F":"halo_part","mu","sigma","MWhalo","growth"};double*w=malloc(8*ns);printf("n %d acc %.2f best lnL %.2f",n,(double)na/ns,best);
  for(int i=0;i<nf;i++){for(int k=0;k<ns;k++)w[k]=out[k][fr[i]];qsort(w,ns,8,cmp);printf(" | %s %.3f (%.3f %.3f)",lab[fr[i]],w[ns/2],w[(int)(.16*ns)],w[(int)(.84*ns)]);if(fr[i]==0){int a=0,b=0,o=0;for(int k=0;k<ns;k++){a+=w[k]<.7;b+=w[k]<.8;o+=w[k]>1;}int m=ns-o;printf(" [95%%>%.3f 95%%<%.3f P<.7 %.4f P<.8 %.4f P>1 %.3f; if<=1: med %.3f 68%% %.3f-%.3f 95%%>%.3f]",w[(int)(.05*ns)],w[(int)(.95*ns)],(double)a/ns,(double)b/ns,(double)o/ns,w[m/2],w[(int)(.16*m)],w[(int)(.84*m)],w[(int)(.05*m)]);}}
  double h1=0,h2=0;for(int k=0;k<ns/2;k++)h1+=out[k][0];for(int k=ns/2;k<ns;k++)h2+=out[k][0];printf(" | halves %.3f %.3f\n",h1/(ns/2),h2/(ns-ns/2));return 0;}
