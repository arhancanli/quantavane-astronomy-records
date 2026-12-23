/* ck2_t3: three bodies, Taylor series of order 22, step from the last coefficients (Jorba and Zou). Units: P_in=1, m1+m2=1.
 stdin lines: id q_in(m2/m1) q_out(m3/m12) R(P_out/P_in) e_in e_out tilt_deg w_in w_out dnode M_in M_out Nout rcol(in a_in)
 out: id fate t(P_out) maxdE rmin12 t10 (first time a_in or a_out off by >10%) steps  [fate 0 kept 1 outer lost 2 exchange/inner lost 3 a changed by >30% for good 4 contact]*/
#include <stdio.h>
#include <math.h>
#include <string.h>
#define N 22
#define PI M_PI
static double m[3],GM=4*PI*PI;
static void el(double mu,double a,double e,double i,double O,double w,double M,double*r,double*v){
 M=remainder(M,2*PI);double E=M+e*sin(M);for(int k=0;k<60;k++){double d=(E-e*sin(E)-M)/(1-e*cos(E));if(d>1)d=1;if(d<-1)d=-1;E-=d;if(fabs(d)<1e-15)break;}
 double n=sqrt(mu/(a*a*a)),c=cos(E),s=sin(E),b=sqrt(1-e*e),x=a*(c-e),y=a*b*s,k=n*a/(1-e*c),vx=-k*s,vy=k*b*c;
 double cO=cos(O),sO=sin(O),cw=cos(w),sw=sin(w),ci=cos(i),si=sin(i);
 double Px=cO*cw-sO*sw*ci,Py=sO*cw+cO*sw*ci,Pz=sw*si,Qx=-cO*sw-sO*cw*ci,Qy=-sO*sw+cO*cw*ci,Qz=cw*si;
 r[0]=Px*x+Qx*y;r[1]=Py*x+Qy*y;r[2]=Pz*x+Qz*y;v[0]=Px*vx+Qx*vy;v[1]=Py*vx+Qy*vy;v[2]=Pz*vx+Qz*vy;}
/* state: jacobi r=x2-x1 , R = x3 - cm(1,2) */
static double r[2][3],v[2][3],cr[2][3],cv[2][3];
static double energy(){double mu=m[0]*m[1]/(m[0]+m[1]),M=m[0]+m[1],mo=M*m[2]/(M+m[2]),k=0,d12=0,d13=0,d23=0;
 for(int j=0;j<3;j++){k+=.5*mu*v[0][j]*v[0][j]+.5*mo*v[1][j]*v[1][j];double a=r[1][j]+m[1]/M*r[0][j],b=r[1][j]-m[0]/M*r[0][j];d12+=r[0][j]*r[0][j];d13+=a*a;d23+=b*b;}
 return k-GM*(m[0]*m[1]/sqrt(d12)+m[0]*m[2]/sqrt(d13)+m[1]*m[2]/sqrt(d23));}
static double ax(int o){double mu=o?GM*(m[0]+m[1]+m[2]):GM*(m[0]+m[1]),r2=0,v2=0;for(int j=0;j<3;j++){r2+=r[o][j]*r[o][j];v2+=v[o][j]*v[o][j];}return 1/(2/sqrt(r2)-v2/mu);}
int main(){char id[64];double qi,qo,R,ei,eo,J,wi,wo,dO,Mi,Mo,Nout,rc;
 while(scanf("%63s %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf",id,&qi,&qo,&R,&ei,&eo,&J,&wi,&wo,&dO,&Mi,&Mo,&Nout,&rc)==14){
  m[0]=1/(1+qi);m[1]=qi/(1+qi);m[2]=qo;double M=1,al=m[0],be=m[1],D=PI/180,ao0=pow(R*R*(1+qo),1./3);
  el(GM,1,ei,J*D,dO*D,wi*D,Mi*D,r[0],v[0]);el(GM*(1+qo),ao0,eo,0,0,wo*D,Mo*D,r[1],v[1]);memset(cr,0,sizeof cr);memset(cv,0,sizeof cv);
  double E0=energy(),t=0,T=Nout*R,dE=0,rm=9,t10=-1,bad=0;int fate=0;long st=0;static double x[2][3][N+3],d[3][3][N+1],s[N+1],u[3][N+1];
  while(t<T){
   for(int o=0;o<2;o++)for(int j=0;j<3;j++){x[o][j][0]=r[o][j];x[o][j][1]=v[o][j];}
   for(int k=0;k<=N-2;k++){
    for(int j=0;j<3;j++){d[0][j][k]=x[0][j][k];d[1][j][k]=x[1][j][k]+be*x[0][j][k];d[2][j][k]=x[1][j][k]-al*x[0][j][k];}
    double w[3][3];
    for(int p=0;p<3;p++){static double S[3][N+1];double sk=0;for(int j=0;j<3;j++)for(int i=0;i<=k;i++)sk+=d[p][j][i]*d[p][j][k-i];S[p][k]=sk;
     if(!k)u[p][0]=1/(sk*sqrt(sk));else{double q=0;for(int i=0;i<k;i++)q+=(-1.5*(k-i)-i)*S[p][k-i]*u[p][i];u[p][k]=q/(k*S[p][0]);}
     for(int j=0;j<3;j++){double q=0;for(int i=0;i<=k;i++)q+=u[p][i]*d[p][j][k-i];w[p][j]=q;}}
    double c=1./((k+1)*(k+2));
    for(int j=0;j<3;j++){x[0][j][k+2]=c*GM*(-w[0][j]+m[2]*(w[2][j]-w[1][j]));x[1][j][k+2]=-c*GM*(1+m[2])*(al*w[1][j]+be*w[2][j]);}}
   double h=1e9;for(int o=0;o<2;o++){double n0=0,a=0,b=0;for(int j=0;j<3;j++){n0+=r[o][j]*r[o][j];a+=x[o][j][N]*x[o][j][N];b+=x[o][j][N-1]*x[o][j][N-1];}
     double g=pow(n0/a,.5/N),f=pow(n0/b,.5/(N-1));if(f<g)g=f;if(g<h)h=g;}
   h*=exp(-2.-.7/(N-1));if(t+h>T)h=T-t+1e-12;
   for(int o=0;o<2;o++)for(int j=0;j<3;j++){double q=0,g=0;for(int k=N;k>=1;k--)q=(q+x[o][j][k])*h;for(int k=N;k>=2;k--)g=g*h+k*x[o][j][k];g*=h;
     double y=q-cr[o][j],z=r[o][j]+y;cr[o][j]=(z-r[o][j])-y;r[o][j]=z;y=g-cv[o][j];z=v[o][j]+y;cv[o][j]=(z-v[o][j])-y;v[o][j]=z;}
   t+=h;st++;double q=sqrt(r[0][0]*r[0][0]+r[0][1]*r[0][1]+r[0][2]*r[0][2]);if(q<rm)rm=q;if(q<rc||q<2e-3){fate=4;break;} if(h<1e-8||st>60000000){fate=5;break;}
   if(st%16==0){double a=ax(0),b=ax(1);double e=fabs(energy()/E0-1);if(e>dE)dE=e;
     if(t10<0&&(fabs(a-1)>.1||fabs(b/ao0-1)>.1||a<0||b<0))t10=t/R;
     if(b<0||b>30*ao0){fate=1;break;} if(a<0||a>3){fate=2;break;} if(fabs(a-1)>.3||fabs(b/ao0-1)>.4){if(++bad>2000){fate=3;break;}}else bad=0;}}
  double e=fabs(energy()/E0-1);if(e>dE)dE=e;printf("%s %d %.1f %.1e %.4f %.1f %ld\n",id,fate,t/R,dE,rm,t10,st);fflush(stdout);}
 return 0;}
