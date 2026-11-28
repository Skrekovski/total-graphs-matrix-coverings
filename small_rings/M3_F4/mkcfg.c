// mkcfg.c -- build the list of sigma-configurations (dominating m-multisets of M_2(F_q), up to symmetry) from orbit
// representatives of dominating k-sets (files given on the command line; each line "k p1..pk").
// Each support S of size k <= m is completed by every multiset of m-k extra copies of points of S; results are
// canonicalised and deduplicated.   usage: mkcfg q m file1 [file2 ...] > cfg
#include "m2lib.h"
static int m; static size_t HCAP=1<<16,HN=0; static unsigned char*H;
static u64 hsh(const unsigned char*c){u64 h=1469598103934665603ULL;for(int i=0;i<m;i++){h^=c[i];h*=1099511628211ULL;}return h;}
static int hins(const unsigned char*c){ // returns 1 if new
  if(HN*2>HCAP){size_t oc=HCAP;unsigned char*old=H;HCAP*=2;H=calloc(HCAP,m+1);HN=0;for(size_t i=0;i<oc;i++)if(old[i*(m+1)])hins(old+i*(m+1)+1);free(old);}
  size_t h=hsh(c)&(HCAP-1);while(H[h*(m+1)]){if(!memcmp(H+h*(m+1)+1,c,m))return 0;h=(h+1)&(HCAP-1);}H[h*(m+1)]=1;memcpy(H+h*(m+1)+1,c,m);HN++;return 1;}
static int S[16],k,T[16];static long long out=0;
static void ext(int n,int from){ if(n==m){unsigned char c[16];canon(T,m,c);if(hins(c)){printf("%d",m);for(int i=0;i<m;i++)printf(" %d",c[i]);printf("\n");out++;}return;}
  for(int i=from;i<k;i++){T[n]=S[i];ext(n+1,i);}}
int main(int argc,char**argv){field_init(atoi(argv[1]));m=atoi(argv[2]);group_init();H=calloc(HCAP,m+1);
  for(int a=3;a<argc;a++){FILE*f=fopen(argv[a],"r");while(fscanf(f,"%d",&k)==1){for(int i=0;i<k;i++)fscanf(f,"%d",&S[i]);if(k>m)continue;
      for(int i=0;i<k;i++)T[i]=S[i];ext(k,0);}fclose(f);}
  fprintf(stderr,"mkcfg q=%d m=%d: %lld configurations\n",q,m,out);}
