#include <math.h>
/* deficit of light: sum over nodes w*I(r)*coverage; x,y planet centre in stellar radii; k planet radius; nodes in planet radii; h node size */
void rings_lc(int nt,const double*x,const double*y,double k,int nn,const float*px,const float*py,const float*w,const float*h,double u1,double u2,double*out){
  float U1=u1,U2=u2,K=k; double kk=k*k/(M_PI*(1-u1/3-u2/6));
  for(int i=0;i<nt;i++){ float X=x[i],Y=y[i]; double d2=x[i]*x[i]+y[i]*y[i]; if(d2>(1+3.6*k)*(1+3.6*k)){out[i]=0;continue;}
    float s=0;
    #pragma clang loop vectorize(enable) interleave(enable)
    for(int j=0;j<nn;j++){ float a=X+K*px[j],b=Y+K*py[j],r2=a*a+b*b,r=sqrtf(r2),c=.5f+(1.f-r)/(K*h[j]); c=c<0?0:(c>1?1:c); float m2=1.f-r2; float m=1.f-sqrtf(m2>0?m2:0); s+=w[j]*c*(1.f-U1*m-U2*m*m);}
    out[i]=s*kk; } }
