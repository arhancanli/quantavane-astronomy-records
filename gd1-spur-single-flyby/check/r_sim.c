/* Referee's own integrator for the Bonaca+2019 encounter set-up (written from the description of the published code). kpc, Myr, Msun.
   pot[0]=kind: 0 log halo (vc,q) ; 1 disk (Miyamoto-Nagai M,a,b) + bulge (Hernquist M,c) + NFW-like halo flattened in density-free potential (vs2, rs, q) */
#include <math.h>
#include <string.h>
static const double G=4.498502151469554e-12;
#define NM 4096
static inline void gal(int n,const double*restrict x,const double*restrict y,const double*restrict z,double*restrict ax,double*restrict ay,double*restrict az,const double*p){
  if(p[0]<.5){ double v2=p[1]*p[1],q2=1./(p[2]*p[2]); for(int i=0;i<n;i++){double f=-v2/(x[i]*x[i]+y[i]*y[i]+z[i]*z[i]*q2); ax[i]=f*x[i]; ay[i]=f*y[i]; az[i]=f*z[i]*q2;} }
  else { double Md=G*p[1],a=p[2],b2=p[3]*p[3],Mb=G*p[4],c=p[5],v2=p[6],rs=p[7],q2=1./(p[8]*p[8]);
    for(int i=0;i<n;i++){ double R2=x[i]*x[i]+y[i]*y[i],z2=z[i]*z[i],s=sqrt(z2+b2),t=a+s,d=R2+t*t,f=-Md/(d*sqrt(d)); double r=sqrt(R2+z2),g=-Mb/(r*(r+c)*(r+c)); double m=sqrt(R2+z2*q2),u=m/rs,h=-v2*rs*(log1p(u)-u/(1+u))/(m*m*m);
      ax[i]=(f+g+h)*x[i]; ay[i]=(f+g+h)*y[i]; az[i]=(f*t/s+g+h*q2)*z[i]; } } }
static double phi(double x,double y,double z,const double*p){ if(p[0]<.5) return .5*p[1]*p[1]*log(x*x+y*y+z*z/(p[2]*p[2]));
  double s=sqrt(z*z+p[3]*p[3]),t=p[2]+s,r=sqrt(x*x+y*y+z*z),m=sqrt(x*x+y*y+z*z/(p[8]*p[8])); return -G*p[1]/sqrt(x*x+y*y+t*t)-G*p[4]/(r+p[5])-p[6]*p[7]*log1p(m/p[7])/m; }
static double AX[3][NM];
static void kick(int n,double X[3][NM],double V[3][NM],double h,const double*p){ gal(n,X[0],X[1],X[2],AX[0],AX[1],AX[2],p); for(int k=0;k<3;k++)for(int i=0;i<n;i++)V[k][i]+=h*AX[k][i]; }
static void drift(int n,double X[3][NM],double V[3][NM],double h){ for(int k=0;k<3;k++)for(int i=0;i<n;i++)X[k][i]+=h*V[k][i]; }
static void lump(int n,double X[3][NM],double V[3][NM],const double*c,double GM,double a,double h){ for(int i=0;i<n;i++){ double x=X[0][i]-c[0],y=X[1][i]-c[1],z=X[2][i]-c[2],r=sqrt(x*x+y*y+z*z)+1e-12,f=-h*GM/(r*(r+a)*(r+a)); V[0][i]+=f*x;V[1][i]+=f*y;V[2][i]+=f*z; } }
static void leap(int n,double X[3][NM],double V[3][NM],double dt,int m,const double*p){ if(m<1)return; kick(n,X,V,.5*dt,p); for(int j=1;j<m;j++){drift(n,X,V,dt);kick(n,X,V,dt,p);} drift(n,X,V,dt);kick(n,X,V,.5*dt,p); }
int orbit(const double*w,const double*p,double dt,int m,double*out){ static double X[3][NM],V[3][NM]; for(int k=0;k<3;k++){X[k][0]=w[k];V[k][0]=w[k+3];} for(int j=0;j<m;j++){for(int k=0;k<3;k++){out[6*j+k]=X[k][0];out[6*j+3+k]=V[k][0];} leap(1,X,V,dt,1,p);} return 0; }
/* par: T(Myr) bx by(kpc) vx vy(kpc/Myr) M rs(kpc) Tgap(Myr); out 6*n, dE n, sub: present place of the lump (6) */
int model(const double*w,const double*p,const double*par,int n,double Ts,double Tenc,double dtf,double dtc,double*out,double*dE,double*sub){
  static double X[3][NM],V[3][NM],S[3][NM],U[3][NM]; double T=par[0]; if(n>NM)return 1;
  for(int k=0;k<3;k++){S[k][0]=w[k];U[k][0]=w[k+3];} int m=(int)ceil(T/dtc); leap(1,S,U,-T/m,m,p);
  double ds=Ts/n; for(int i=0;i<n;i++){ for(int k=0;k<3;k++){X[k][i]=S[k][0];V[k][i]=U[k][0];} leap(1,S,U,ds,1,p);} 
  int ig=(int)(par[7]/ds); if(ig<0||ig>=n)return 2; double xg[3],vg[3]; for(int k=0;k<3;k++){xg[k]=X[k][ig];vg[k]=V[k][ig];}
  double bi[3]={vg[2],0,-vg[0]},bj[3]={vg[1]*bi[2]-vg[2]*bi[1],vg[2]*bi[0]-vg[0]*bi[2],vg[0]*bi[1]-vg[1]*bi[0]},a=0,b=0; for(int k=0;k<3;k++){a+=bi[k]*bi[k];b+=bj[k]*bj[k];} a=sqrt(a);b=sqrt(b); double B[3]; for(int k=0;k<3;k++)B[k]=par[1]*bi[k]/a+par[2]*bj[k]/b;
  double vi[3]={vg[1]*B[2]-vg[2]*B[1],vg[2]*B[0]-vg[0]*B[2],vg[0]*B[1]-vg[1]*B[0]},vj[3]={B[1]*vi[2]-B[2]*vi[1],B[2]*vi[0]-B[0]*vi[2],B[0]*vi[1]-B[1]*vi[0]}; a=b=0; for(int k=0;k<3;k++){a+=vi[k]*vi[k];b+=vj[k]*vj[k];} a=sqrt(a);b=sqrt(b);
  for(int k=0;k<3;k++){S[k][0]=xg[k]+B[k];U[k][0]=par[3]*vi[k]/a+par[4]*vj[k]/b;}
  m=(int)round(Tenc/dtf); leap(1,S,U,-dtf,m,p); leap(n,X,V,-dtf,m,p); for(int i=0;i<n;i++)dE[i]=.5*(V[0][i]*V[0][i]+V[1][i]*V[1][i]+V[2][i]*V[2][i])+phi(X[0][i],X[1][i],X[2][i],p);
  double c[3]; for(int k=0;k<3;k++)c[k]=S[k][0]; kick(n,X,V,.5*dtf,p); lump(n,X,V,c,G*par[5],par[6],.5*dtf); kick(1,S,U,.5*dtf,p);
  for(int j=0;j<2*m;j++){ drift(n,X,V,dtf); drift(1,S,U,dtf); for(int k=0;k<3;k++)c[k]=S[k][0]; double h=j==2*m-1?.5*dtf:dtf; kick(n,X,V,h,p); lump(n,X,V,c,G*par[5],par[6],h); kick(1,S,U,h,p); }
  for(int i=0;i<n;i++)dE[i]-=.5*(V[0][i]*V[0][i]+V[1][i]*V[1][i]+V[2][i]*V[2][i])+phi(X[0][i],X[1][i],X[2][i],p);
  m=(int)ceil((T-Tenc)/dtc); if(m>0){ leap(n,X,V,(T-Tenc)/m,m,p); leap(1,S,U,(T-Tenc)/m,m,p);} 
  for(int i=0;i<n;i++)for(int k=0;k<3;k++){out[6*i+k]=X[k][i];out[6*i+3+k]=V[k][i];} for(int k=0;k<3;k++){sub[k]=S[k][0];sub[k+3]=U[k][0];} return 0; }
