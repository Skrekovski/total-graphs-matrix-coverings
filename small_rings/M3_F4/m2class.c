// m2class.c -- orbit representatives of dominating k-SETS (distinct points) of M_2(F_q) under the full symmetry group
// (translations, Z -> G Z H, transpose, Frobenius).
// Every k-set (k>=2) is equivalent to one containing {0, E11} (if it has two points at rank distance 1) or
// to one containing {0, I} with all pairwise differences invertible.  Phase A enumerates all dominating k-sets containing
// {0,E11}, phase B all dominating k-sets containing {0,I} with all differences of rank 2; all are canonicalised.
// usage: m2class q k > file      output lines: "k p1 ... pk"
#include "m2lib.h"
static int K; static int S[16]; static long long leaves=0;
// hash set of canonical forms
static size_t HCAP=1<<22; static unsigned char *HT_; static size_t HN=0;
static u64 hsh(const unsigned char*c){u64 h=1469598103934665603ULL;for(int i=0;i<K;i++){h^=c[i];h*=1099511628211ULL;}return h;}
static void hinsert(const unsigned char*c){
  if(HN*2>HCAP){size_t oc=HCAP;unsigned char*old=HT_;HCAP*=2;HT_=calloc(HCAP,K+1);HN=0;for(size_t i=0;i<oc;i++)if(old[i*(K+1)])hinsert(old+i*(K+1)+1);free(old);}
  size_t h=hsh(c)&(HCAP-1);while(HT_[h*(K+1)]){if(!memcmp(HT_+h*(K+1)+1,c,K))return;h=(h+1)&(HCAP-1);}
  HT_[h*(K+1)]=1;memcpy(HT_+h*(K+1)+1,c,K);HN++;}
static void leaf(int n){leaves++;unsigned char c[16];canon(S,n,c);hinsert(c);}
static int phaseB=0;
static void addfree(int n,const u64*AL,int start){ // add K-n arbitrary allowed points with index >= start
  if(n==K){leaf(n);return;}
  for(int p=start;p<P;p++){if(!((AL[p>>6]>>(p&63))&1))continue;
    if(phaseB){int ok=1;for(int i=0;i<n;i++)if(PRANK[PADD[p][PNEG[S[i]]]]!=2){ok=0;break;}if(!ok)continue;}
    S[n]=p;addfree(n+1,AL,p+1);}}
static void dfs(int n,const u64*U,const u64*AL){
  int e=1;for(int w=0;w<W2;w++)if(U[w])e=0;
  if(e){addfree(n,AL,0);return;}
  if(n==K)return;
  int x=-1,best=1<<30;
  for(int w=0;w<W2;w++){u64 u=U[w];while(u){int y=w*64+__builtin_ctzll(u);u&=u-1;int c=0;for(int v=0;v<W2;v++)c+=__builtin_popcountll(AL[v]&BALL[y][v]);if(c<best){best=c;x=y;}}}
  u64 al[4];memcpy(al,AL,sizeof al);
  for(int w=0;w<W2;w++){u64 c=AL[w]&BALL[x][w];while(c){int d=w*64+__builtin_ctzll(c);c&=c-1;
    al[d>>6]&=~(1ULL<<(d&63));
    if(phaseB){int ok=1;for(int i=0;i<n;i++)if(PRANK[PADD[d][PNEG[S[i]]]]!=2){ok=0;break;}if(!ok)continue;}
    S[n]=d;u64 U2[4];for(int v=0;v<W2;v++)U2[v]=U[v]&~BALL[d][v];dfs(n+1,U2,al);}}}
int main(int argc,char**argv){field_init(atoi(argv[1]));K=atoi(argv[2]);group_init();
  double t0=now();HT_=calloc(HCAP,K+1);
  for(phaseB=0;phaseB<2;phaseB++){
    int p2=phaseB?rep_of_rank[2]:rep_of_rank[1];S[0]=0;S[1]=p2;
    u64 U[4],AL[4];for(int w=0;w<W2;w++){U[w]=FULLB[w]&~BALL[0][w]&~BALL[p2][w];AL[w]=FULLB[w];}
    AL[0]&=~1ULL;AL[p2>>6]&=~(1ULL<<(p2&63));
    if(phaseB){for(int p=0;p<P;p++)if(PRANK[p]<2||PRANK[PADD[p][PNEG[p2]]]<2)AL[p>>6]&=~(1ULL<<(p&63));}
    dfs(2,U,AL);
    fprintf(stderr,"phase %d: leaves=%lld orbits so far=%zu time=%.1fs\n",phaseB,leaves,HN,now()-t0);}
  long long cnt=0;
  for(size_t i=0;i<HCAP;i++)if(HT_[i*(K+1)]){unsigned char*c=HT_+i*(K+1)+1;int T[16];for(int j=0;j<K;j++)T[j]=c[j];
    if(!dominates(T,K)){fprintf(stderr,"BUG: rep not dominating\n");return 1;}
    printf("%d",K);for(int j=0;j<K;j++)printf(" %d",c[j]);printf("\n");cnt++;}
  fprintf(stderr,"q=%d k=%d: %lld orbits of dominating %d-sets (NL=%d stab1=%d stab2=%d) time %.1fs\n",q,K,cnt,K,NL,NSTAB[1],NSTAB[2],now()-t0);
}
