/* Pass 32 auditor code, written independently of the builder's. (1) Affine alignment, free end gaps. (2) Weighted conditional logit. */
#include <stdlib.h>
#include <string.h>
#include <math.h>
/* out[i]=query base at ref i (4 if gap); ins[i]=1 beside an insertion. Returns 0 if ok. */
int align(const unsigned char*r,int n,const unsigned char*q,int m,unsigned char*out,unsigned char*ins){
  const int MA=2,MI=-4,GO=-6,GE=-2,NEG=-100000000; long W=m+1;
  unsigned char*T=malloc((size_t)(n+1)*W); int*H=malloc(W*4),*F=malloc(W*4); if(!T||!H||!F)return 1;
  for(int j=0;j<=m;j++){H[j]=0;F[j]=NEG;T[j]=0;}
  int best=0,bi=0,bj=m;
  for(int i=1;i<=n;i++){int diag=H[0];H[0]=0;int E=NEG;unsigned char*t=T+(size_t)i*W;t[0]=0;
    for(int j=1;j<=m;j++){int f1=H[j]+GO,f2=F[j]+GE;unsigned char b=0;if(f2>f1){F[j]=f2;b|=4;}else F[j]=f1;
      int e1=H[j-1]+GO,e2=E+GE;if(e2>e1){E=e2;b|=8;}else E=e1;
      int s=diag+((r[i-1]==q[j-1]&&r[i-1]<4)?MA:MI);diag=H[j];int h=s,c=1;if(F[j]>h){h=F[j];c=2;}if(E>h){h=E;c=3;}H[j]=h;t[j]=b|c;}
    if(H[m]>best){best=H[m];bi=i;bj=m;}}
  for(int j=0;j<=m;j++)if(H[j]>best){best=H[j];bi=n;bj=j;}
  memset(out,4,n);memset(ins,0,n);int i=bi,j=bj,st=0;
  while(i>0&&j>0){unsigned char t=T[(size_t)i*W+j];
    if(!st){int c=t&3;if(c==1){out[i-1]=q[j-1];i--;j--;}else st=c;}
    else if(st==2){if(!(t&4))st=0;i--;}
    else{if(!(t&8))st=0;if(i>0)ins[i-1]=1;if(i<n)ins[i]=1;j--;}}
  free(T);free(H);free(F);return 0;}
/* Per stratum: log-likelihood, gradient g[p], information I[p*p], by differentiating the elementary symmetric polynomial recursion. */
void clogit(int ns,const int*start,const int*k,const double*X,const double*y,int p,const double*b,double*ll,double*g,double*I){
  int C=1+p+p*p,mk=0;for(int s=0;s<ns;s++)if(k[s]>mk)mk=k[s];double*S=malloc((size_t)(mk+1)*C*8);
  for(int s=0;s<ns;s++){int a=start[s],n=start[s+1]-a,K=k[s];memset(S,0,(size_t)(K+1)*C*8);S[0]=1;double ls=0,mu=0,yl=0;
    double*e=malloc(n*8);for(int i=0;i<n;i++){double t=0;for(int c=0;c<p;c++)t+=X[(long)(a+i)*p+c]*b[c];e[i]=t;mu+=t/n;if(y[a+i]>0)yl+=t;}
    double sh=log((double)K/(n-K))-mu;
    for(int i=0;i<n;i++){const double*x=X+(long)(a+i)*p;double u=exp(e[i]+sh);int J=i+1<K?i+1:K;
      for(int j=J;j>=1;j--){double*N=S+(long)j*C,*O=N-C;if(O[0]==0)continue;N[0]+=u*O[0];
        for(int c=0;c<p;c++){N[1+c]+=u*(O[1+c]+O[0]*x[c]);for(int d=0;d<p;d++)N[1+p+c*p+d]+=u*(O[1+p+c*p+d]+O[1+c]*x[d]+x[c]*O[1+d]+O[0]*x[c]*x[d]);}}
      double m=0;for(int j=0;j<=J;j++)if(S[(long)j*C]>m)m=S[(long)j*C];if(m>1e60){for(long z=0;z<(long)(J+1)*C;z++)S[z]/=m;ls+=log(m);}}
    double*Z=S+(long)K*C;ll[s]=yl+K*sh-log(Z[0])-ls;
    for(int c=0;c<p;c++){double q=0;for(int i=0;i<n;i++)if(y[a+i]>0)q+=X[(long)(a+i)*p+c];g[s*p+c]=q-Z[1+c]/Z[0];
      for(int d=0;d<p;d++)I[(long)s*p*p+c*p+d]=Z[1+p+c*p+d]/Z[0]-Z[1+c]/Z[0]*Z[1+d]/Z[0];}
    free(e);}
  free(S);}
