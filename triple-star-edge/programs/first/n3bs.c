/* Third integrator: Bulirsch-Stoer with step control in Jacobi coordinates (relative tolerance 1e-13), for orbits that become very eccentric, where fixed steps fail.
 same input line as n3 (scheme and steps ignored); output as n3 plus the smallest distance of the inner pair in AU. status 1 unbound, 2 a changed by more than 2 */
#include <stdio.h>
#include <math.h>
#include <string.h>
#define GG 39.476926421373
#define KM 9
static double m1,m2,m3,M,T_;
static void rhs(const double*y,double*d){ const double*r=y,*R=y+3; double s1=0,s2=0,sa=0,sb=0,a[3],b[3],f1=m2/M,f2=m1/M; /* a: star1->3 , b: star2->3 */
 for(int k=0;k<3;k++){a[k]=R[k]+f1*r[k];b[k]=R[k]-f2*r[k];s1+=r[k]*r[k];sa+=a[k]*a[k];sb+=b[k]*b[k];}
 s1=GG*M/(s1*sqrt(s1));sa=GG/(sa*sqrt(sa));sb=GG/(sb*sqrt(sb));
 for(int k=0;k<3;k++){d[k]=y[6+k];d[3+k]=y[9+k];d[6+k]=-s1*r[k]+m3*(sb*b[k]-sa*a[k]);d[9+k]=-T_*(m1*sa*a[k]+m2*sb*b[k])/M;}}
static double kepE(double A,double e){double E=A+e*sin(A);for(int i=0;i<80;i++){double d=(E-e*sin(E)-A)/(1-e*cos(E));E-=d;if(fabs(d)<1e-15)break;}return E;}
static void el(double mu,double P,double e,double w,double A,double inc,double Om,double*r,double*v){double a=cbrt(mu*P*P/(4*M_PI*M_PI)),E=kepE(A,e),n=2*M_PI/P,X=a*(cos(E)-e),b=a*sqrt(1-e*e),Y=b*sin(E),Ed=n/(1-e*cos(E)),VX=-a*sin(E)*Ed,VY=b*cos(E)*Ed,cw=cos(w),sw=sin(w),ci=cos(inc),si=sin(inc),cO=cos(Om),sO=sin(Om);
 double p[3]={cO*cw-sO*sw*ci,sO*cw+cO*sw*ci,sw*si},q[3]={-cO*sw-sO*cw*ci,-sO*sw+cO*cw*ci,cw*si};for(int k=0;k<3;k++){r[k]=X*p[k]+Y*q[k];v[k]=VX*p[k]+VY*q[k];}}
static void ae(double mu,const double*r,const double*v,double*a,double*e){double R=0,v2=0,rv=0,s=0;for(int k=0;k<3;k++){R+=r[k]*r[k];v2+=v[k]*v[k];rv+=r[k]*v[k];}R=sqrt(R);*a=1/(2/R-v2/mu);for(int k=0;k<3;k++){double q=(v2/mu-1/R)*r[k]-rv/mu*v[k];s+=q*q;}*e=sqrt(s);}
static double en(const double*y){double r=0,sa=0,sb=0,v=0,V=0;for(int k=0;k<3;k++){double a=y[3+k]+m2/M*y[k],b=y[3+k]-m1/M*y[k];r+=y[k]*y[k];sa+=a*a;sb+=b*b;v+=y[6+k]*y[6+k];V+=y[9+k]*y[9+k];}return .5*m1*m2/M*v+.5*M*m3/T_*V-GG*(m1*m2/sqrt(r)+m1*m3/sqrt(sa)+m2*m3/sqrt(sb));}
static double nrm(const double*x){return sqrt(x[0]*x[0]+x[1]*x[1]+x[2]*x[2]);}
static int step(double*y,double H,double*yo,int*ku){ double Tb[KM][KM][12],d0[12],a[12],b[12],c[12],d[12];rhs(y,d0);
 for(int k=0;k<KM;k++){int n=2*(k+1);double h=H/n;memcpy(a,y,96);for(int i=0;i<12;i++)b[i]=y[i]+h*d0[i];for(int s=1;s<n;s++){rhs(b,d);for(int i=0;i<12;i++){c[i]=a[i]+2*h*d[i];a[i]=b[i];b[i]=c[i];}}rhs(b,d);for(int i=0;i<12;i++)Tb[k][0][i]=.5*(b[i]+a[i]+h*d[i]);
  for(int j=1;j<=k;j++){double q=(double)(k+1)/(k-j+1);q=1/(q*q-1);for(int i=0;i<12;i++)Tb[k][j][i]=Tb[k][j-1][i]+(Tb[k][j-1][i]-Tb[k-1][j-1][i])*q;}
  if(k>=3){double er=0;for(int g=0;g<4;g++){double e[3];for(int i=0;i<3;i++)e[i]=Tb[k][k][3*g+i]-Tb[k][k-1][3*g+i];double z=nrm(e)/nrm(&Tb[k][k][3*g]);if(z>er)er=z;}if(er<1e-13){memcpy(yo,Tb[k][k],96);*ku=k;return 1;}}}
 return 0;}
int main(){char id[96];double Pi,ei,wi,Mi,Po,eo,wo,Mo,inc,nod,norb;int sch,spo;
 while(scanf("%95s %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %d %d",id,&m1,&m2,&m3,&Pi,&ei,&wi,&Mi,&Po,&eo,&wo,&Mo,&inc,&nod,&norb,&sch,&spo)==17){
  Pi/=365.25;Po/=365.25;M=m1+m2;T_=M+m3;double y[12],z[12];el(GG*M,Pi,ei,wi,Mi,0,0,y,y+6);el(GG*T_,Po,eo,wo,Mo,inc*M_PI/180,nod*M_PI/180,y+3,y+9);
  double E0=en(y),t=0,H=Pi/8,dE=0,a0,A0,e,am=1e9,aM=0,Am=1e9,AM=0,eM=0,EM=0,rm=1e9,nx=Po/7.3,tb=norb;ae(GG*M,y,y+6,&a0,&e);ae(GG*T_,y+3,y+9,&A0,&e);int st=0,k;long bad=0;
  while(t<norb*Po){ if(!step(y,H,z,&k)){H*=.4;if(++bad>200000000||H<1e-12){st=3;tb=t/Po;break;}continue;} memcpy(y,z,96);t+=H;if(k<=5)H*=1.35;else if(k>=8)H*=.75;double r=nrm(y);if(r<rm)rm=r;if(r<.0055){st=4;tb=t/Po;break;}
   if(t>=nx){nx+=Po/7.3;double ai,e1,ao,e2;ae(GG*M,y,y+6,&ai,&e1);ae(GG*T_,y+3,y+9,&ao,&e2);double de=fabs(en(y)/E0-1);if(de>dE)dE=de;
    if(!(ao>0)||!(ai>0)||e2>=1||e1>=1||!isfinite(ao)){st=1;tb=t/Po;break;}if(ai<am)am=ai;if(ai>aM)aM=ai;if(ao<Am)Am=ao;if(ao>AM)AM=ao;if(e1>eM)eM=e1;if(e2>EM)EM=e2;if(ai>2*a0||ai<.5*a0||ao>2*A0||ao<.5*A0){st=2;tb=t/Po;break;}}}
  printf("%s %d %.4g %.2e %.4f %.4f %.4f %.4f %.4f %.3f %.5f\n",id,st,tb,dE,am/a0,aM/a0,Am/A0,AM/A0,eM,EM,rm);fflush(stdout);}
 return 0;}
