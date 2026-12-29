// Transmission of an isothermal atmosphere; called from hyfwd.py. gcc -O3 -march=native -ffast-math -shared -fPIC
#include <stdlib.h>
#include <math.h>
#include <string.h>
void run(int nd,int ng,int nP,int nn,int nb,int NL,int K,const int*iT,const double*X,const double*xh2,const double*xhe,const double*H,const double*L,const double*TT,const double*PG,const float*S,const double*C,int nT,const int*ptr,const double*LP,const double*PcI,const double*phi,const float*Rf,double*out){
 float*a=aligned_alloc(64,((size_t)(nP+1)*nn*4/64+2)*64),*cc=aligned_alloc(64,((size_t)nn*4/64+2)*64),*ta=aligned_alloc(64,((size_t)nn*4/64+2)*64); double*cum=malloc(NL*nb*8),*tr=malloc(NL*nb*8),d=LP[1]-LP[0]; int ip[256]; double fp[256];
 for(int l=0;l<NL;l++){int j=0; while(j<nP-2&&LP[l]>log(PG[j+1]))j++; ip[l]=j; double f=(LP[l]-log(PG[j]))/(log(PG[j+1])-log(PG[j])); fp[l]=f<0?0:f>1?1:f;}
 for(int q=0;q<nd;q++){ int j=iT[q]; double N1=1./(1.380649e-16*TT[j]); memset(a,0,(size_t)nP*nn*4);
  for(int g=0;g<ng;g++){float x=X[q*ng+g]*N1*L[q]*1e6; if(x<=0)continue; for(int p=0;p<nP;p++){const float*s=S+((size_t)((size_t)j*ng+g)*nP+p)*nn; float*r=a+(size_t)p*nn; for(int n=0;n<nn;n++)r[n]+=x*s[n];}}
  double c1=xh2[q]*xh2[q]*N1*N1*L[q]*.70710678*1e12,c2=xh2[q]*xhe[q]*N1*N1*L[q]*.70710678*1e12; float rr=xh2[q]*N1*L[q]*1e6; const double*Ca=C+(size_t)j*nn,*Cb=C+(size_t)(nT+j)*nn; for(int n=0;n<nn;n++)cc[n]=c1*Ca[n]+c2*Cb[n];
  for(int l=0;l<NL;l++){double pp=exp(LP[l]); float u=pp*(1-fp[l]),v=pp*fp[l],w=pp*pp,r=pp*rr; const float*A=a+(size_t)ip[l]*nn,*B=A+nn;
   for(int n=0;n<nn;n++){float t=u*A[n]+v*B[n]+w*cc[n]+r*Rf[n]; t=t<60.f?t:60.f; t*=.03125f; float y=1.f+t*(1.f+t*(.5f+t*(.1666667f+t*.0416667f))); y*=y;y*=y;y*=y;y*=y;y*=y; ta[n]=1.f-1.f/y;}
   for(int b=0;b<nb;b++){float z=0; for(int n=ptr[b];n<ptr[b+1];n++)z+=ta[n]; tr[l*nb+b]=z/(ptr[b+1]-ptr[b]);}}
  for(int b=0;b<nb;b++)cum[b]=0; for(int l=1;l<NL;l++)for(int b=0;b<nb;b++)cum[l*nb+b]=cum[(l-1)*nb+b]+.5*(tr[l*nb+b]+tr[(l-1)*nb+b])*d;
  for(int k=0;k<K;k++){double z=(PcI[q*K+k]-LP[0])/d; int i=(int)z; if(i>NL-2)i=NL-2; double f=z-i,lo=LP[NL-1]-PcI[q*K+k],ph=phi[q*K+k]; for(int b=0;b<nb;b++){double s0=tr[i*nb+b],s1=tr[(i+1)*nb+b],top=cum[i*nb+b]+d*f*(s0+.5*f*(s1-s0)); out[((size_t)q*K+k)*nb+b]=H[q]*(ph*(top+lo)+(1-ph)*cum[(NL-1)*nb+b]);}}}
 free(a);free(cc);free(ta);free(cum);free(tr);}
