/* weighted C-SVC dual on N points stacked twice (labels +1 then -1); libsvm second-order working set selection, no shrinking.
   min .5 a'Qa - e'a, y'a=0, 0<=a<=C. a holds the start on entry, the solution on exit. gap0 = violation at the start. */
#include <math.h>
#include <stdlib.h>
void smo(double *K,int *pN,double *C,double *a,double *tol,int *maxit,int *it,double *gap0,double *gap){
 int N=*pN,n=2*N,i,j,t;double *G=malloc(n*sizeof(double)),*f=calloc(N,sizeof(double));
 for(j=0;j<N;j++){double d=a[j]-a[j+N];if(d!=0)for(i=0;i<N;i++)f[i]+=d*K[i+(size_t)N*j];}
 for(i=0;i<N;i++){G[i]=f[i]-1;G[i+N]=-f[i]-1;}
 *it=0;
 for(;;){double gm=-INFINITY,gM=-INFINITY,best=INFINITY;i=-1;j=-1;
  for(t=0;t<n;t++){if(t<N){if(a[t]<C[t]&&-G[t]>gm){gm=-G[t];i=t;}}else if(a[t]>0&&G[t]>gm){gm=G[t];i=t;}}
  if(i<0){*gap=0;break;} int ii=i%N;double *Ki=K+(size_t)N*ii;
  for(t=0;t<n;t++){int tt=t%N;int low=t<N?a[t]>0:a[t]<C[t];if(!low)continue;double yG=t<N?G[t]:-G[t];if(yG>gM)gM=yG;double b=gm+yG;
   if(b>0){double q=K[ii+(size_t)N*ii]+K[tt+(size_t)N*tt]-2*Ki[tt];if(q<=0)q=1e-12;double o=-b*b/q;if(o<=best){best=o;j=t;}}}
  *gap=gm+gM; if(*it==0)*gap0=*gap; if(*gap<*tol||j<0||*it>=*maxit)break;
  int jj=j%N;double yi=i<N?1:-1,yj=j<N?1:-1,q=K[ii+(size_t)N*ii]+K[jj+(size_t)N*jj]-2*Ki[jj];if(q<=0)q=1e-12;
  double d=(-yi*G[i]+yj*G[j])/q; /* a_i += yi d, a_j -= yj d */
  double hi=yi>0?C[i]-a[i]:a[i],hj=yj>0?a[j]:C[j]-a[j];int bi=0,bj=0;if(d>=hi){d=hi;bi=1;}if(d>=hj){bi=bi&&hj==hi;d=hj;bj=1;}
  a[i]+=yi*d;a[j]-=yj*d;if(bi)a[i]=yi>0?C[i]:0;if(bj)a[j]=yj>0?0:C[j];
  double *Kj=K+(size_t)N*jj;for(t=0;t<N;t++){double u=d*(Ki[t]-Kj[t]);G[t]+=u;G[t+N]-=u;} (*it)++;}
 free(G);free(f);}
