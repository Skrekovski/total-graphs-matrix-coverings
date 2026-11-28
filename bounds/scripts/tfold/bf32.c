/* bf32.c: exhaustive check of t-fold singular-sum coverings of M_3(F_2) of size k.
   Normalisation: 0 and J_r in D (r = minimal rank of a difference); remaining k-2 members
   enumerated over all other matrices in increasing order. Usage: bf32 t k */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef struct { uint64_t w[8]; } bs;
static int det2(int m){ /* bits: row i col j -> bit 3i+j */
  int a[3][3]; for(int i=0;i<3;i++)for(int j=0;j<3;j++)a[i][j]=(m>>(3*i+j))&1;
  return (a[0][0]&((a[1][1]&a[2][2])^(a[1][2]&a[2][1])))^(a[0][1]&((a[1][0]&a[2][2])^(a[1][2]&a[2][0])))^(a[0][2]&((a[1][0]&a[2][1])^(a[1][1]&a[2][0])));
}
static int rk(int m){ if(!m) return 0; if(det2(m)) return 3;
  int r0=m&7,r1=(m>>3)&7,r2=(m>>6)&7; int rows[3]={r0,r1,r2};
  /* rank 1 iff all nonzero rows equal */ int v=0; for(int i=0;i<3;i++) if(rows[i]){ if(v && rows[i]!=v) return 2; v=rows[i]; } return 1; }
bs cov[512]; int t,k;
long found=0;
int idx[16];
static int check(int n){ /* counters cnt bits up to value >= t (t<=3) using saturating 2-bit counter */
  for(int w=0;w<8;w++){ uint64_t c0=0,c1=0; /* count in binary, saturate at 3 */
    for(int i=0;i<n;i++){ uint64_t x=cov[idx[i]].w[w]; uint64_t car=c0&x; c0^=x; uint64_t sat=c1&car; c1|=car; c0|=sat; c1|=sat; }
    uint64_t ok = (t==1)? (c0|c1) : (t==2)? c1 : (c0&c1);
    if(ok!=~0ULL) return 0; }
  return 1; }
int main(int argc,char**argv){ t=atoi(argv[1]); k=atoi(argv[2]);
  for(int d=0;d<512;d++){ for(int w=0;w<8;w++)cov[d].w[w]=0; for(int X=0;X<512;X++) if(!det2(X^d)) cov[d].w[X>>6]|=1ULL<<(X&63);}
  int J[4]={0,1,1|16,1|16|256};
  for(int r=1;r<=3;r++){ long cnt=0; found=0;
    idx[0]=0; idx[1]=J[r]; int m=k-2;
    /* enumerate m-subsets of {1..511}\{J_r}, with all pairwise difference ranks >= r */
    int c[16]; for(int i=0;i<m;i++)c[i]=i+1;
    int ok=1;
    while(1){
      int good=1; for(int i=0;i<m&&good;i++){ if(c[i]==J[r]) good=0; }
      if(good){ for(int i=0;i<m;i++) idx[2+i]=c[i];
        for(int a=0;a<k&&good;a++)for(int b=a+1;b<k&&good;b++) if(rk(idx[a]^idx[b])<r) good=0; }
      if(good){ cnt++; if(check(k)){ found++; if(found<=3){printf("r=%d SAT:",r); for(int i=0;i<k;i++)printf(" %d",idx[i]); printf("\n");} } }
      int i=m-1; while(i>=0 && c[i]==511-(m-1-i)) i--; if(i<0) break; c[i]++; for(int j=i+1;j<m;j++)c[j]=c[j-1]+1;
    }
    printf("t=%d k=%d r=%d: candidates %ld, coverings found %ld\n",t,k,r,cnt,found); fflush(stdout);
  }
  return 0; }
