// planar_bruteforce.c -- exhaustive test of the planar bound (Proposition 4.5 of the companion paper) for small primes p.
// Enumerates ALL weight functions n: AG(2,p) -> Z_{>=0} of total weight m = p+k (1<=k<=p-2) and keeps those satisfying
//  (O) for every direction, the weights of the p parallel lines form a lacunary profile;
//  (F) for every affine point Z with n(Z)=0 lying on a weight-0 line n0: the weights of the other p lines through Z,
//      in an affine coordinate of the pencil with n0 at infinity, form a lacunary profile (checked for every such n0).
// Lacunary: prod_a (1 - a z)^{w_a} has zero coefficient of z^i for k < i < p.
// Planar Theorem (p prime): every solution has at most k+1 points of positive weight.
// usage: ./planar_bruteforce p m      output: number of solutions, histogram of the number N of distinct points, max line weight.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int p,m,k,n[64],inv[64]; long long nsol=0,hist[64],histA[64]; long long nO=0;
int lac(int*w){ int f[64]; memset(f,0,sizeof(f)); f[0]=1;
  for(int a=0;a<p;a++) for(int t=0;t<w[a];t++) for(int i=p-1;i>=1;i--) f[i]=((f[i]-a*f[i-1])%p+p)%p;
  for(int i=k+1;i<p;i++) if(f[i]) return 0; return 1; }
int check(){
  int w[64];
  // (O): direction t finite: lines x*t' ... use lines  y - t x = c (slope t), c in F_p ; vertical: x = c
  for(int t=0;t<=p;t++){ memset(w,0,sizeof(int)*p);
    for(int x=0;x<p;x++)for(int y=0;y<p;y++) if(n[x*p+y]){ int c=(t<p)?(((y-t*x)%p)+p)%p:x; w[c]+=n[x*p+y]; }
    if(!lac(w)) return 0; }
  nO++;
  // (F)
  for(int x0=0;x0<p;x0++)for(int y0=0;y0<p;y0++){ if(n[x0*p+y0]) continue;
    int wt[64]; memset(wt,0,sizeof(wt));        // wt[t] = weight of the line through Z with slope t (t=p vertical)
    for(int x=0;x<p;x++)for(int y=0;y<p;y++) if(n[x*p+y]){ int dx=((x-x0)%p+p)%p, dy=((y-y0)%p+p)%p; int t=dx?(dy*inv[dx])%p:p; wt[t]+=n[x*p+y]; }
    for(int t0=0;t0<=p;t0++) if(wt[t0]==0){ memset(w,0,sizeof(int)*p);
      for(int t=0;t<=p;t++){ if(t==t0) continue; int a;
        if(t0==p) a=t; else if(t==p) a=0; else a=inv[((t-t0)%p+p)%p];
        w[a]+=wt[t]; }
      if(!lac(w)) return 0; } }
  return 1; }
void rec(int i,int left){
  if(i==p*p){ if(left) return; if(check()){ nsol++; int N=0,mx=0; for(int j=0;j<p*p;j++) if(n[j])N++;
      for(int t=0;t<=p;t++)for(int c=0;c<p;c++){int s=0; for(int x=0;x<p;x++)for(int y=0;y<p;y++){int cc=(t<p)?(((y-t*x)%p)+p)%p:x; if(cc==c)s+=n[x*p+y];} if(s>mx)mx=s;}
      hist[N]++; if(mx<=k) histA[N]++;
      if(N>k+1){ printf("COUNTEREXAMPLE N=%d:",N); for(int j=0;j<p*p;j++) if(n[j]) printf(" (%d,%d):%d",j/p,j%p,n[j]); printf("\n"); } }
    return; }
  if(i==p*p-1){ n[i]=left; rec(i+1,0); n[i]=0; return; }
  for(int a=0;a<=left;a++){ n[i]=a; rec(i+1,left-a); } n[i]=0; }
int main(int argc,char**argv){ p=atoi(argv[1]); m=atoi(argv[2]); k=m-p;
  for(int a=1;a<p;a++) for(int b=1;b<p;b++) if((a*b)%p==1) inv[a]=b;
  rec(0,m);
  printf("p=%d m=%d k=%d: weight functions satisfying (O): %lld; satisfying (O)+(F): %lld\n",p,m,k,nO,nsol);
  for(int N=0;N<64;N++) if(hist[N]) printf("   N=%d distinct points: %lld solutions (%lld of them with all line weights <= k)\n",N,hist[N],histA[N]);
  return 0; }
