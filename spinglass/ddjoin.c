/* Pfaffian elimination of exact.py in double-double arithmetic (~32 digits). build: cc -O3 -ffp-contract=off -shared -fPIC -o ddjoin.so ddjoin.c -lm */
#include <math.h>
#include <stdlib.h>
typedef long I;
#define TWOSUM(a,b,s,e) { s=(a)+(b); double bb_=s-(a); e=((a)-(s-bb_))+((b)-bb_); }
static inline void mul(double ah,double al,double bh,double bl,double*h,double*l){ double p=ah*bh,e=fma(ah,bh,-p); e+=ah*bl+al*bh; *h=p+e; *l=e-(*h-p); }
static inline void add(double ah,double al,double bh,double bl,double*h,double*l){ double s,e,t,f; TWOSUM(ah,bh,s,e); TWOSUM(al,bl,t,f); e+=t; double h1=s+e; e=e-(h1-s); e+=f; *h=h1+e; *l=e-(*h-h1); }
static inline void quo(double ah,double al,double bh,double bl,double*h,double*l){ double q=ah/bh,ph,pl,rh,rl; mul(bh,bl,q,0,&ph,&pl); add(ah,al,-ph,-pl,&rh,&rl); double q2=rh/bh; mul(bh,bl,q2,0,&ph,&pl); add(rh,rl,-ph,-pl,&rh,&rl); double q3=rh/bh; double s=q+q2,e=q2-(s-q); add(s,e,q3,0,h,l); }
/* eliminate pairs (n-2,n-1),... down to size nE; partner entries get +1. returns ln Pf */
static double elim(I n,I nE,double*H,double*L){
  double lz=0,*w=malloc(4*n*sizeof(double)),*uh=w,*ul=w+n,*vh=w+2*n,*vl=w+3*n;
  for(I b=n-1;b>=nE+1;b-=2){ I a=b-1; double ph,pl; add(H[a*n+b],L[a*n+b],1,0,&ph,&pl); lz+=log(ph)+pl/ph;
    for(I i=0;i<a;i++){uh[i]=H[i*n+a];ul[i]=L[i*n+a];vh[i]=H[i*n+b];vl[i]=L[i*n+b];}
    for(I i=0;i<a;i++){ double ch,cl,dh,dl; quo(-uh[i],-ul[i],ph,pl,&ch,&cl); quo(vh[i],vl[i],ph,pl,&dh,&dl); double*rh=H+i*n,*rl=L+i*n;
      #pragma clang loop vectorize(enable)
      for(I j=i+1;j<a;j++){ double x,y,z,t; mul(dh,dl,uh[j],ul[j],&x,&y); mul(ch,cl,vh[j],vl[j],&z,&t); add(x,y,z,t,&x,&y); add(rh[j],rl[j],x,y,&rh[j],&rl[j]); } } }
  free(w); return lz; }
/* lp logical position, src 0 cut line/1/2, idx index in source; z=exp(-2 beta cum) per end; S matrices as (hi,lo) */
double joindd(I n,I nE,const I*lp,const I*src,const I*idx,const I*perm,const double*pos,const double*z,I m1,const double*S1h,const double*S1l,I m2,const double*S2h,const double*S2l,double*oh,double*ol){
  double*H=malloc(n*n*sizeof(double)),*L=malloc(n*n*sizeof(double));
  for(I i=0;i<n;i++)for(I j=i+1;j<n;j++){ double h=0,l=0; I a=idx[i],b=idx[j];
    if(src[i]==src[j]){ if(src[i]==0){ if(pos[a]>pos[b]) quo(z[a],0,z[b],0,&h,&l); else quo(z[b],0,z[a],0,&h,&l);} else if(src[i]==1){h=S1h[a*m1+b];l=S1l[a*m1+b];} else {h=S2h[a*m2+b];l=S2l[a*m2+b];} }
    if(lp[i]>lp[j]){h=-h;l=-l;} H[i*n+j]=h;L[i*n+j]=l; }
  double lz=elim(n,nE,H,L);
  for(I i=0;i<nE;i++){ oh[i*nE+i]=ol[i*nE+i]=0; for(I j=i+1;j<nE;j++){ I a=perm[i],b=perm[j]; if(a>b){I t=a;a=b;b=t;} oh[i*nE+j]=oh[j*nE+i]=H[a*n+b]; ol[i*nE+j]=ol[j*nE+i]=L[a*n+b]; } }
  free(H);free(L); return lz; }
/* close: ends 0..m-1 in cyclic order against one line with free ends */
double closedd(I m,const double*pos,const double*z,const double*Sh,const double*Sl){
  I n=2*m; double*H=calloc(n*n,sizeof(double)),*L=calloc(n*n,sizeof(double));
  /* storage: pair k = (leg k, partner k), innermost = last leg; logical order legs 0..m-1, partners m-1..0 */
  for(I i=0;i<m;i++)for(I j=i+1;j<m;j++){ double h,l; H[(2*i)*n+2*j]=Sh[i*m+j]; L[(2*i)*n+2*j]=Sl[i*m+j];
    if(pos[i]>pos[j]) quo(z[i],0,z[j],0,&h,&l); else quo(z[j],0,z[i],0,&h,&l); H[(2*i+1)*n+2*j+1]=-h; L[(2*i+1)*n+2*j+1]=-l; }
  double lz=elim(n,0,H,L); free(H);free(L); return lz; }
