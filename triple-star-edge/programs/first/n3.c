/* Three bodies, two different symplectic schemes. Units Msun, AU, yr (G=4 pi^2).
 A: order-4 six-stage Runge-Kutta-Nystroem splitting of Blanes and Moan (2002, SRKN6b), direct forces in inertial coordinates.
 B: Wisdom-Holman leapfrog (order 2, Jacobi coordinates, own universal-variable Kepler solver).
 args per run on stdin: id m1 m2 m3 Pin(d) ein winf Min Pout eout wout Mout inc(deg) node(deg) norb scheme steps_per_inner_orbit
 output: id status(0 kept,1 broken,2 a changed by >2, 3 close step failure) t/Pout  max|dE/E| ain_min ain_max aout_min aout_max ein_max eout_max */
#include <stdio.h>
#include <math.h>
#include <string.h>
#define GG 39.476926421373
typedef double V[3];
static double m[3];
static inline void acc(double x[3][3],double a[3][3]){ memset(a,0,72); for(int i=0;i<3;i++)for(int j=i+1;j<3;j++){double dx=x[j][0]-x[i][0],dy=x[j][1]-x[i][1],dz=x[j][2]-x[i][2],r2=dx*dx+dy*dy+dz*dz,k=GG/(r2*sqrt(r2));double p=k*m[j],q=k*m[i];a[i][0]+=p*dx;a[i][1]+=p*dy;a[i][2]+=p*dz;a[j][0]-=q*dx;a[j][1]-=q*dy;a[j][2]-=q*dz;}}
static double kepE(double M,double e){double E=M+e*sin(M);for(int i=0;i<60;i++){double d=(E-e*sin(E)-M)/(1-e*cos(E));E-=d;if(fabs(d)<1e-14)break;}return E;}
static void el2rv(double mu,double P,double e,double w,double M,double inc,double Om,V r,V v){double a=cbrt(mu*P*P/(4*M_PI*M_PI)),E=kepE(M,e),n=2*M_PI/P,X=a*(cos(E)-e),b=a*sqrt(1-e*e),Y=b*sin(E),Ed=n/(1-e*cos(E)),VX=-a*sin(E)*Ed,VY=b*cos(E)*Ed;
 double cw=cos(w),sw=sin(w),ci=cos(inc),si=sin(inc),cO=cos(Om),sO=sin(Om);double Px=cO*cw-sO*sw*ci,Py=sO*cw+cO*sw*ci,Pz=sw*si,Qx=-cO*sw-sO*cw*ci,Qy=-sO*sw+cO*cw*ci,Qz=cw*si;
 r[0]=X*Px+Y*Qx;r[1]=X*Py+Y*Qy;r[2]=X*Pz+Y*Qz;v[0]=VX*Px+VY*Qx;v[1]=VX*Py+VY*Qy;v[2]=VX*Pz+VY*Qz;}
static void ae(double mu,V r,V v,double*a,double*e){double R=sqrt(r[0]*r[0]+r[1]*r[1]+r[2]*r[2]),v2=v[0]*v[0]+v[1]*v[1]+v[2]*v[2],rv=r[0]*v[0]+r[1]*v[1]+r[2]*v[2];*a=1/(2/R-v2/mu);double s=0;for(int k=0;k<3;k++){double q=(v2/mu-1/R)*r[k]-rv/mu*v[k];s+=q*q;}*e=sqrt(s);}
static double energy(double x[3][3],double v[3][3]){double E=0;for(int i=0;i<3;i++){E+=.5*m[i]*(v[i][0]*v[i][0]+v[i][1]*v[i][1]+v[i][2]*v[i][2]);for(int j=i+1;j<3;j++){double d=0;for(int k=0;k<3;k++)d+=(x[i][k]-x[j][k])*(x[i][k]-x[j][k]);E-=GG*m[i]*m[j]/sqrt(d);}}return E;}
static void jac(double x[3][3],V r1,V r2){double M=m[0]+m[1];for(int k=0;k<3;k++){r1[k]=x[1][k]-x[0][k];r2[k]=x[2][k]-(m[0]*x[0][k]+m[1]*x[1][k])/M;}}
static void unjac(V r1,V r2,double x[3][3]){double M=m[0]+m[1],T=M+m[2];for(int k=0;k<3;k++){double c=-m[2]/T*r2[k];x[2][k]=c+r2[k];x[0][k]=c-m[1]/M*r1[k];x[1][k]=c+m[0]/M*r1[k];}}
static void kep(double mu,V r,V v,double h){ /* universal variables, Newton on s */
 double R=sqrt(r[0]*r[0]+r[1]*r[1]+r[2]*r[2]),v2=v[0]*v[0]+v[1]*v[1]+v[2]*v[2],u=r[0]*v[0]+r[1]*v[1]+r[2]*v[2],be=2*mu/R-v2,s=h/R,c1,c2,c3,g0,g1,g2,g3,f,fp;
 for(int i=0;i<40;i++){double z=be*s*s; if(z>1e-3){double q=sqrt(z);c1=sin(q)/q;c2=(1-cos(q))/z;c3=(1-c1)/z;}else if(z<-1e-3){double q=sqrt(-z);c1=sinh(q)/q;c2=(1-cosh(q))/z;c3=(1-c1)/z;}else{c1=1-z/6*(1-z/20*(1-z/42));c2=.5-z/24*(1-z/30*(1-z/56));c3=1/6.-z/120*(1-z/42*(1-z/72));}
  g1=s*c1;g2=s*s*c2;g3=s*s*s*c3;g0=1-be*g2;f=R*g1+u*g2+mu*g3-h;fp=R*g0+u*g1+mu*g2;double d=f/fp;s-=d;if(fabs(d)<1e-15*fabs(s)+1e-18&&i>1)break;}
 {double z=be*s*s;if(z>1e-3){double q=sqrt(z);c1=sin(q)/q;c2=(1-cos(q))/z;c3=(1-c1)/z;}else if(z<-1e-3){double q=sqrt(-z);c1=sinh(q)/q;c2=(1-cosh(q))/z;c3=(1-c1)/z;}else{c1=1-z/6*(1-z/20*(1-z/42));c2=.5-z/24*(1-z/30*(1-z/56));c3=1/6.-z/120*(1-z/42*(1-z/72));}g1=s*c1;g2=s*s*c2;g3=s*s*s*c3;g0=1-be*g2;}
 double F=1-mu*g2/R,G=h-mu*g3;double nr[3],R2=0;for(int k=0;k<3;k++){nr[k]=F*r[k]+G*v[k];}R2=R*g0+u*g1+mu*g2;double Fd=-mu*g1/(R2*R),Gd=1-mu*g2/R2;for(int k=0;k<3;k++){v[k]=Fd*r[k]+Gd*v[k];r[k]=nr[k];}}
static void kickJ(double h,V r1,V r2,V v1,V v2){ /* interaction part: true acceleration minus the two Kepler ones */
 double x[3][3],a[3][3],a1[3],a2[3],M=m[0]+m[1],T=M+m[2];unjac(r1,r2,x);acc(x,a);double R1=sqrt(r1[0]*r1[0]+r1[1]*r1[1]+r1[2]*r1[2]),R2=sqrt(r2[0]*r2[0]+r2[1]*r2[1]+r2[2]*r2[2]);
 for(int k=0;k<3;k++){a1[k]=a[1][k]-a[0][k]+GG*M*r1[k]/(R1*R1*R1);a2[k]=a[2][k]-(m[0]*a[0][k]+m[1]*a[1][k])/M+GG*T*r2[k]/(R2*R2*R2);v1[k]+=h*a1[k];v2[k]+=h*a2[k];}}
int main(){char id[64];double Pi,ei,wi,Mi,Po,eo,wo,Mo,inc,nod,norb;int sch,spo;
 static const double b[7]={0.0829844064174052,0.396309801498368,-0.0390563049223486,0,-0.0390563049223486,0.396309801498368,0.0829844064174052},aa[6]={0.245298957184271,0.604872665711080,0,0,0.604872665711080,0.245298957184271};double B[7],A[6];memcpy(B,b,sizeof b);memcpy(A,aa,sizeof aa);B[3]=1-2*(B[0]+B[1]+B[2]);A[2]=A[3]=.5-(A[0]+A[1]);
 while(scanf("%63s %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %d %d",id,m,m+1,m+2,&Pi,&ei,&wi,&Mi,&Po,&eo,&wo,&Mo,&inc,&nod,&norb,&sch,&spo)==17){
  Pi/=365.25;Po/=365.25;double M=m[0]+m[1],T=M+m[2],x[3][3],v[3][3],a[3][3];V r1,r2,v1,v2;el2rv(GG*M,Pi,ei,wi,Mi,0,0,r1,v1);el2rv(GG*T,Po,eo,wo,Mo,inc*M_PI/180,nod*M_PI/180,r2,v2);unjac(r1,r2,x);unjac(v1,v2,v);
  double E0=energy(x,v),dE=0,h=Pi/spo,a0,e0,A0,E1,am=1e9,aM=0,Am=1e9,AM=0,eM=0,EM=0;ae(GG*M,r1,v1,&a0,&e0);ae(GG*T,r2,v2,&A0,&E1);long nst=(long)(norb*Po/h),chk=(long)(Po/h/7.3)+1,s;int st=0;double tb=norb;
  if(sch==1)kickJ(h/2,r1,r2,v1,v2);
  for(s=1;s<=nst;s++){
   if(sch==0){for(int g=0;g<6;g++){acc(x,a);double q=B[g]*h,p=A[g]*h;for(int i=0;i<3;i++)for(int k=0;k<3;k++){v[i][k]+=q*a[i][k];x[i][k]+=p*v[i][k];}}acc(x,a);for(int i=0;i<3;i++)for(int k=0;k<3;k++)v[i][k]+=B[6]*h*a[i][k];}
   else{kep(GG*M,r1,v1,h);kep(GG*T,r2,v2,h);kickJ(h,r1,r2,v1,v2);}
   if(s%chk==0){double ai,e_i,ao,e_o;if(sch==0){jac(x,r1,r2);jac(v,v1,v2);}ae(GG*M,r1,v1,&ai,&e_i);ae(GG*T,r2,v2,&ao,&e_o);
     if(sch==1){V w1,w2;memcpy(w1,v1,24);memcpy(w2,v2,24);kickJ(-h/2,r1,r2,w1,w2);unjac(r1,r2,x);unjac(w1,w2,v);}
     double de=fabs(energy(x,v)/E0-1);if(de>dE)dE=de;
     if(!(ao>0)||!(ai>0)||e_o>=1||e_i>=1||!isfinite(ao)){st=1;tb=s*h/Po;break;}
     if(ai<am)am=ai;if(ai>aM)aM=ai;if(ao<Am)Am=ao;if(ao>AM)AM=ao;if(e_i>eM)eM=e_i;if(e_o>EM)EM=e_o;
     if(ai>2*a0||ai<.5*a0||ao>2*A0||ao<.5*A0){st=2;tb=s*h/Po;break;}}}
  printf("%s %d %.4g %.2e %.4f %.4f %.4f %.4f %.3f %.3f\n",id,st,tb,dE,am/a0,aM/a0,Am/A0,AM/A0,eM,EM);fflush(stdout);}
 return 0;}
