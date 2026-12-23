/* Orbits of a test body in  Phi(x) = -1/r + F(x),  F = sum_l phi_l(r) P_l(cos theta),  G = M = a0 = 1, external field along +z.
   Regularised leapfrog (logarithmic Hamiltonian): dt = r ds.  With W = 1/r - v^2/2 the binding energy of the Kepler part,
     drift  x += v ds/(v^2/2+W) ,   kick  v += r ds (-x/r^3 + f),  W -= r ds f.(v_old+v_new)/2 ,   f = -grad F.
   The step is time-symmetric; without F every step stays on the exact conic for any eccentricity, and close to the star F is only a
   small push, so very narrow orbits are followed too.  Optional fourth-order composition (Suzuki, five stages).
   phi_l are C2 cubic splines in ln r and f is their exact gradient.  om: slow turning of the external field about the y axis.
   build: cc -O3 -march=native -shared -fPIC -o liborb.so orbits.c -lm */
#include <math.h>
typedef struct {const double*c;int nl;const int*l;int nr;double x0,d;} Pot;
static void pert(const Pot*p,const double*x,double*F,double*a){                      /* F and f only, without the Newtonian part */
  *F=0;a[0]=a[1]=a[2]=0;if(!p->nl)return;
  double r2=x[0]*x[0]+x[1]*x[1]+x[2]*x[2],r=sqrt(r2),c=x[2]/r,f=0,dr=0,dc=0,P[16],Q[16];
  double t=(.5*log(r2)-p->x0)/p->d;int i=(int)t;if(i<0)i=0;if(i>p->nr-2)i=p->nr-2;double w=t-i,in=1;if(w<0){w=0;in=0;}if(w>1)w=1;
  int L=p->l[p->nl-1];P[0]=1;P[1]=c;Q[0]=0;Q[1]=1;for(int k=2;k<=L;k++){P[k]=((2*k-1)*c*P[k-1]-(k-1)*P[k-2])/k;Q[k]=Q[k-2]+(2*k-1)*P[k-1];}
  for(int k=0;k<p->nl;k++){const double*q=p->c+4*((long)k*(p->nr-1)+i);double v=((q[0]*w+q[1])*w+q[2])*w+q[3],g=((3*q[0]*w+2*q[1])*w+q[2])/p->d;
    f+=v*P[p->l[k]];dr+=g*P[p->l[k]];dc+=v*Q[p->l[k]];}
  *F=f;if(!in)return;dr/=r;double s=-dr/r+dc*c/r2;a[0]=s*x[0];a[1]=s*x[1];a[2]=s*x[2]-dc/r;
}
void phi_acc(const double*c,int nl,const int*l,int nr,double x0,double d,long n,const double*X,double*phi,double*A){
  Pot p={c,nl,l,nr,x0,d};for(long i=0;i<n;i++){const double*x=X+3*i;pert(&p,x,phi+i,A+3*i);double r=sqrt(x[0]*x[0]+x[1]*x[1]+x[2]*x[2]);phi[i]-=1/r;for(int k=0;k<3;k++)A[3*i+k]-=x[k]/(r*r*r);}}
/* X: n x 6 start, h: step in s per orbit, NN: number of steps of each orbit, marks: sorted fractions of NN at which x,v (field frame) and dt/ds are stored,
   out: nm x n x 7, info: n x 4 = energy at the start, at the end, time in the sampling window (after the fraction burn), largest |E/E0-1| at the marks */
void run(const double*c,int nl,const int*l,int nr,double x0,double d,long n,const double*X,const double*h,const long*NN,int four,double om,
         double burn,int nm,const double*marks,double*out,double*info){
  Pot p={c,nl,l,nr,x0,d};const double q=1/(4-pow(4.,1./3));double S[5]={q,q,1-4*q,q,q};int ns=5;if(!four){S[0]=1;ns=1;}
#define VV (.5*(v[0]*v[0]+v[1]*v[1]+v[2]*v[2]))
#define RR sqrt(x[0]*x[0]+x[1]*x[1]+x[2]*x[2])
  for(long i=0;i<n;i++){
    long N=NN[i],m0=(long)(burn*N);double x[3],v[3],a[3],y[3],b[3],F,t=0,t0=0,worst=0;int m=0;for(int k=0;k<3;k++){x[k]=X[6*i+k];v[k]=X[6*i+3+k];}
    pert(&p,x,&F,a);double W=1/RR-VV,E0=-W+F;
    for(long j=0;j<N;j++){
      if(j==m0)t0=t;
      for(int s=0;s<ns;s++){
        double hh=h[i]*S[s],g=.5*hh/(VV+W);for(int k=0;k<3;k++)x[k]+=g*v[k];t+=g;
        if(om!=0){double cs=cos(om*t),sn=sin(om*t);y[0]=cs*x[0]-sn*x[2];y[1]=x[1];y[2]=sn*x[0]+cs*x[2];pert(&p,y,&F,b);a[0]=cs*b[0]+sn*b[2];a[1]=b[1];a[2]=-sn*b[0]+cs*b[2];}
        else pert(&p,x,&F,a);
        double r=RR,dt=hh*r,r3=r*r*r,w=0;for(int k=0;k<3;k++){double vn=v[k]+dt*(a[k]-x[k]/r3);w+=a[k]*.5*(v[k]+vn);v[k]=vn;}W-=dt*w;
        g=.5*hh/(VV+W);for(int k=0;k<3;k++)x[k]+=g*v[k];t+=g;}
      while(m<nm&&(long)(marks[m]*N)==j){double*o=out+7*((long)m*n+i);double cs=cos(om*t),sn=sin(om*t);
        o[0]=cs*x[0]-sn*x[2];o[1]=x[1];o[2]=sn*x[0]+cs*x[2];o[3]=cs*v[0]-sn*v[2];o[4]=v[1];o[5]=sn*v[0]+cs*v[2];o[6]=h[i]*RR;
        if(om==0){pert(&p,x,&F,a);double e=fabs((VV-1/RR+F)/E0-1);if(e>worst)worst=e;}m++;}
    }
    pert(&p,x,&F,a);info[4*i]=E0;info[4*i+1]=VV-1/RR+F;info[4*i+2]=t-t0;info[4*i+3]=worst;
  }
}
