/* Single flyby on a line of stars on the GD-1 orbit. Our own code (24 Dec 2026). Units kpc, Myr, Msun.
   Force: flattened logarithmic halo (v0,q,rc) + Miyamoto-Nagai disc (Md,a,b) + Hernquist bulge (Mb,c). Lump: Hernquist sphere (m,rs).
   The time steps near the closest approach follow the size of the flyby, so that small distances are resolved. */
#include <math.h>
#define G 4.498502e-12
typedef struct {double v2,q2i,rc2,GMd,a,b2,GMb,c;} Pot;
static void set(const double *p, Pot *P){P->v2=p[0]*p[0];P->q2i=1/(p[1]*p[1]);P->rc2=p[2]*p[2];P->GMd=G*p[3];P->a=p[4];P->b2=p[5]*p[5];P->GMb=G*p[6];P->c=p[7];}
static void kick(int n,const double*restrict x,const double*restrict y,const double*restrict z,double*restrict u,double*restrict v,double*restrict w,const Pot*P,double dt){
  double v2=P->v2,qi=P->q2i,rc2=P->rc2;
  if(P->GMd==0&&P->GMb==0){ for(int i=0;i<n;i++){double f=-dt*v2/(x[i]*x[i]+y[i]*y[i]+z[i]*z[i]*qi+rc2); u[i]+=f*x[i];v[i]+=f*y[i];w[i]+=f*z[i]*qi;} return; }
  double g=P->GMd,a=P->a,b2=P->b2,gb=P->GMb,c=P->c;
  for(int i=0;i<n;i++){ double R2=x[i]*x[i]+y[i]*y[i],z2=z[i]*z[i]; double f=-dt*v2/(R2+z2*qi+rc2); double s=sqrt(z2+b2),t=a+s,D=R2+t*t; double h=-dt*g/(D*sqrt(D)); double r=sqrt(R2+z2),k=-dt*gb/(r*(r+c)*(r+c));
    double A=f+h+k; u[i]+=A*x[i]; v[i]+=A*y[i]; w[i]+=(f*qi+h*t/s+k)*z[i]; } }
static void drift(int n,double*restrict x,double*restrict y,double*restrict z,const double*restrict u,const double*restrict v,const double*restrict w,double dt){for(int i=0;i<n;i++){x[i]+=dt*u[i];y[i]+=dt*v[i];z[i]+=dt*w[i];}}
static void lump(int n,const double*restrict x,const double*restrict y,const double*restrict z,double*restrict u,double*restrict v,double*restrict w,const double*p,double gm,double rs,double dt){
  double px=p[0],py=p[1],pz=p[2]; for(int i=0;i<n;i++){double a=x[i]-px,b=y[i]-py,c=z[i]-pz,r=sqrt(a*a+b*b+c*c)+1e-12,f=-dt*gm/(r*(r+rs)*(r+rs));u[i]+=f*a;v[i]+=f*b;w[i]+=f*c;}}
static void leap(int n,double**q,const Pot*P,double dt,int ns){ kick(n,q[0],q[1],q[2],q[3],q[4],q[5],P,.5*dt); for(int k=0;k<ns;k++){drift(n,q[0],q[1],q[2],q[3],q[4],q[5],dt);kick(n,q[0],q[1],q[2],q[3],q[4],q[5],P,k<ns-1?dt:.5*dt);} }
static double phi(double x,double y,double z,const Pot*P){double R2=x*x+y*y,s=sqrt(z*z+P->b2),r=sqrt(R2+z*z);return .5*P->v2*log(R2+z*z*P->q2i+P->rc2)-(P->GMd>0?P->GMd/sqrt(R2+(P->a+s)*(P->a+s)):0)-P->GMb/(r+P->c);}
void orbit(const double*w0,const double*pot,double dt,int every,int nout,double*out){Pot P;set(pot,&P);double s[6];double*q[6];for(int k=0;k<6;k++){s[k]=w0[k];q[k]=s+k;} for(int i=0;i<nout;i++){for(int k=0;k<6;k++)out[6*i+k]=s[k];leap(1,q,&P,dt,every);} }
/* w0: today's phase-space point at the gap (phi1=-40). par: T,bx,by,vx,vy,m,rs,tau (tau: shift of the impact point along the orbit, Myr).
   n stars from -half to +half Myr around the impact star. out: 6*n numbers (x..,y..,...,vz..), dE: n */
int model(const double*w0,const double*pot,const double*par,int n,double half,double*out,double*dE){
  Pot P;set(pot,&P); double T=par[0],bx=par[1],by=par[2],V=hypot(par[3],par[4]),m=par[5],rs=par[6],tau=par[7]; double *q[6]; for(int k=0;k<6;k++)q[k]=out+k*n;
  double s[6];double*p[6];for(int k=0;k<6;k++){s[k]=w0[k];p[k]=s+k;}
  double tt=-T+tau; int ns=(int)ceil(fabs(tt)/.5); leap(1,p,&P,tt/ns,ns);
  int c=n/2; double dt=half/c,g[6]; for(int k=0;k<6;k++){g[k]=s[k];q[k][c]=s[k];}
  for(int i=c+1;i<n;i++){leap(1,p,&P,dt/2,2);for(int k=0;k<6;k++)q[k][i]=s[k];} for(int k=0;k<6;k++)s[k]=g[k]; for(int i=c-1;i>=0;i--){leap(1,p,&P,-dt/2,2);for(int k=0;k<6;k++)q[k][i]=s[k];}
  double vx=g[3],vy=g[4],vz=g[5],bi[3]={vz,0,-vx},bj[3]={vy*bi[2]-vz*bi[1],vz*bi[0]-vx*bi[2],vx*bi[1]-vy*bi[0]},A=0,B=0; for(int k=0;k<3;k++){A+=bi[k]*bi[k];B+=bj[k]*bj[k];}
  double b[3],l[6]; for(int k=0;k<3;k++)b[k]=bx*bi[k]/sqrt(A)+by*bj[k]/sqrt(B);
  double vi[3]={vy*b[2]-vz*b[1],vz*b[0]-vx*b[2],vx*b[1]-vy*b[0]},vj[3]={b[1]*vi[2]-b[2]*vi[1],b[2]*vi[0]-b[0]*vi[2],b[0]*vi[1]-b[1]*vi[0]};A=B=0;for(int k=0;k<3;k++){A+=vi[k]*vi[k];B+=vj[k]*vj[k];}
  for(int k=0;k<3;k++){l[k]=g[k]+b[k];l[3+k]=par[3]*vi[k]/sqrt(A)+par[4]*vj[k]/sqrt(B);} double*L[6];for(int k=0;k<6;k++)L[k]=l+k;
  /* time grid symmetric about the closest approach: dt grows from a third of the crossing time to 0.25 Myr, out to Tenc */
  double vs=sqrt(vx*vx+vy*vy+vz*vz),vr=sqrt(V*V+vs*vs),w=.25*sqrt(bx*bx+by*by+rs*rs*.25)/vr,Te=12,h[4000];int nh=0;double t=0; double al=.12*V/vr; if(al<.02)al=.02; if(w<2e-5)w=2e-5;
  while(t<Te&&nh<4000){double d=sqrt(w*w+al*al*t*t);if(d>.25)d=.25;if(t+d>Te)d=Te-t+1e-12;h[nh++]=d;t+=d;} if(nh>=4000)return 1;
  for(int i=0;i<nh;i++){leap(1,L,&P,-h[i],1);} /* fine steps back */ for(int i=0;i<nh;i++)leap(n,q,&P,-h[i],1);
  for(int i=0;i<n;i++)dE[i]=.5*(q[3][i]*q[3][i]+q[4][i]*q[4][i]+q[5][i]*q[5][i])+phi(q[0][i],q[1][i],q[2][i],&P);
  double gm=G*m; for(int j=0;j<2*nh;j++){double d=j<nh?h[nh-1-j]:h[j-nh];
    kick(n,q[0],q[1],q[2],q[3],q[4],q[5],&P,.5*d);lump(n,q[0],q[1],q[2],q[3],q[4],q[5],l,gm,rs,.5*d);kick(1,L[0],L[1],L[2],L[3],L[4],L[5],&P,.5*d);
    drift(n,q[0],q[1],q[2],q[3],q[4],q[5],d);drift(1,L[0],L[1],L[2],L[3],L[4],L[5],d);
    kick(n,q[0],q[1],q[2],q[3],q[4],q[5],&P,.5*d);lump(n,q[0],q[1],q[2],q[3],q[4],q[5],l,gm,rs,.5*d);kick(1,L[0],L[1],L[2],L[3],L[4],L[5],&P,.5*d);}
  for(int i=0;i<n;i++)dE[i]=.5*(q[3][i]*q[3][i]+q[4][i]*q[4][i]+q[5][i]*q[5][i])+phi(q[0][i],q[1][i],q[2][i],&P)-dE[i];
  double R=T-t; if(R>0){ns=(int)ceil(R/1.);leap(n,q,&P,R/ns,ns);} return nh; }
