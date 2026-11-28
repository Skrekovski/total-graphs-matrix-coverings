// m2lib.h -- field F_q (q in {2,3,4}) and M_2(F_q) tables, symmetry group of the domination problem on M_2(F_q).
// A point of M_2 is [[a0,a1],[a2,a3]] with index a0 + q a1 + q^2 a2 + q^3 a3 (P = q^4 <= 256 points).
// A vector of F_q^2 (v0,v1) has index v0 + q v1.  "Domination": Z is dominated by p iff det(Z-p)=0 (rank(Z-p)<=1).
#ifndef M2LIB_H
#define M2LIB_H
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <sys/time.h>
typedef uint64_t u64;
static int q,P,Q2,W2; // W2 = words per M_2 bitset (<=4)
static int FADD[4][4],FMUL[4][4],FNEG[4],FINV[4],FSUB[4][4],FFROB[4];
static int PADD[256][256],PNEG[256],PRANK[256];
static u64 BALL[256][4];
static int OUTER[16][16]; // OUTER[x][y] = x y (x column, y row)
static int PSCAL[4][256];
static u64 FULLB[4];
static double now(){struct timeval t;gettimeofday(&t,0);return t.tv_sec+1e-6*t.tv_usec;}
static inline int pe(int p,int i){int s=1;for(int k=0;k<i;k++)s*=q;return (p/s)%q;}
static int pidx(const int*a){return a[0]+q*(a[1]+q*(a[2]+q*a[3]));}
static void field_init(int qq){q=qq;
  for(int a=0;a<q;a++)for(int b=0;b<q;b++){
    if(q==3){FADD[a][b]=(a+b)%3;FMUL[a][b]=a*b%3;}
    else if(q==2){FADD[a][b]=a^b;FMUL[a][b]=a&b;}
    else{static const int M4[4][4]={{0,0,0,0},{0,1,2,3},{0,2,3,1},{0,3,1,2}};FADD[a][b]=a^b;FMUL[a][b]=M4[a][b];}}
  for(int a=0;a<q;a++)for(int b=0;b<q;b++){if(FADD[a][b]==0)FNEG[a]=b;if(FMUL[a][b]==1)FINV[a]=b;}
  for(int a=0;a<q;a++)for(int b=0;b<q;b++)FSUB[a][b]=FADD[a][FNEG[b]];
  for(int a=0;a<q;a++)FFROB[a]=(q==4)?FMUL[a][a]:a;
  P=q*q*q*q;Q2=q*q;W2=(P+63)/64;
  for(int x=0;x<P;x++){int a[4];for(int i=0;i<4;i++)a[i]=pe(x,i);
    int d=FSUB[FMUL[a[0]][a[3]]][FMUL[a[1]][a[2]]];PRANK[x]=x==0?0:(d?2:1);
    int n[4];for(int i=0;i<4;i++)n[i]=FNEG[a[i]];PNEG[x]=pidx(n);
    for(int s=0;s<q;s++){int b[4];for(int i=0;i<4;i++)b[i]=FMUL[s][a[i]];PSCAL[s][x]=pidx(b);}
    for(int y=0;y<P;y++){int b[4];for(int i=0;i<4;i++)b[i]=FADD[a[i]][pe(y,i)];PADD[x][y]=pidx(b);}}
  memset(BALL,0,sizeof BALL);memset(FULLB,0,sizeof FULLB);
  for(int x=0;x<P;x++){FULLB[x>>6]|=1ULL<<(x&63);for(int y=0;y<P;y++)if(PRANK[PADD[x][PNEG[y]]]<=1)BALL[x][y>>6]|=1ULL<<(y&63);}
  for(int x=0;x<Q2;x++)for(int y=0;y<Q2;y++){int x0=x%q,x1=x/q,y0=y%q,y1=y/q;int a[4]={FMUL[x0][y0],FMUL[x0][y1],FMUL[x1][y0],FMUL[x1][y1]};OUTER[x][y]=pidx(a);}
}
// ---------------- linear symmetry group L of M_2: Z -> G f(Z) H, f in {id, transpose, Frobenius, both}, mod scalars ----------
static int NL; static unsigned char *LPERM; // NL permutations of P points
static int rep_of_rank[3]; static int *STABL[3],NSTAB[3]; static int *HT; // HT[t] = index of an element mapping t to rep_of_rank[rank t]
static void mat2mul(const int*a,const int*b,int*c){c[0]=FADD[FMUL[a[0]][b[0]]][FMUL[a[1]][b[2]]];c[1]=FADD[FMUL[a[0]][b[1]]][FMUL[a[1]][b[3]]];
  c[2]=FADD[FMUL[a[2]][b[0]]][FMUL[a[3]][b[2]]];c[3]=FADD[FMUL[a[2]][b[1]]][FMUL[a[3]][b[3]]];}
static void group_init(void){
  int gl[256][4],ng=0;for(int x=0;x<P;x++)if(PRANK[x]==2){for(int i=0;i<4;i++)gl[ng][i]=pe(x,i);ng++;}
  int nf=(q==4)?2:1;
  NL=0;LPERM=malloc((size_t)ng*ng*4*P);
  for(int gi=0;gi<ng;gi++){int*G=gl[gi];int f=-1;for(int i=0;i<4;i++)if(G[i]){f=i;break;}if(G[f]!=1)continue;
    for(int hi=0;hi<ng;hi++)for(int tr=0;tr<2;tr++)for(int fr=0;fr<nf;fr++){
      unsigned char*pm=LPERM+(size_t)NL*P;
      for(int x=0;x<P;x++){int a[4];for(int i=0;i<4;i++)a[i]=pe(x,i);if(tr){int t=a[1];a[1]=a[2];a[2]=t;}if(fr)for(int i=0;i<4;i++)a[i]=FFROB[a[i]];
        int t1[4],t2[4];mat2mul(G,a,t1);mat2mul(t1,gl[hi],t2);pm[x]=(unsigned char)pidx(t2);}
      NL++;}}
  rep_of_rank[1]=1; {int a[4]={1,0,0,1};rep_of_rank[2]=pidx(a);}
  HT=malloc(P*sizeof(int));for(int t=0;t<P;t++)HT[t]=-1;
  for(int r=1;r<=2;r++){STABL[r]=malloc(NL*sizeof(int));NSTAB[r]=0;}
  for(int g=0;g<NL;g++){unsigned char*pm=LPERM+(size_t)g*P;
    for(int r=1;r<=2;r++)if(pm[rep_of_rank[r]]==rep_of_rank[r])STABL[r][NSTAB[r]++]=g;
    for(int t=1;t<P;t++)if(HT[t]<0&&pm[t]==rep_of_rank[PRANK[t]])HT[t]=g;}
  for(int t=1;t<P;t++)if(HT[t]<0){printf("group_init: no map for %d\n",t);exit(1);}
}
// canonical form of a multiset S of k points under translations and L. out: sorted k bytes (lexicographically minimal)
static int cmpu8(const void*a,const void*b){return *(const unsigned char*)a-*(const unsigned char*)b;}
static void sort_small(unsigned char*a,int k){for(int i=1;i<k;i++){unsigned char v=a[i];int j=i-1;while(j>=0&&a[j]>v){a[j+1]=a[j];j--;}a[j+1]=v;}}
static void canon(const int*S,int k,unsigned char*out){
  // vertex keys
  long key[16];
  for(int i=0;i<k;i++){int mult=0,d1=0,d2=0;for(int j=0;j<k;j++){int r=PRANK[PADD[S[j]][PNEG[S[i]]]];if(r==0)mult++;else if(r==1)d1++;else d2++;}key[i]=(long)mult*1000000+d1*1000+d2;}
  // refine once: add sum of neighbour keys by rank
  long key2[16];for(int i=0;i<k;i++){long s1=0,s2=0;for(int j=0;j<k;j++){int r=PRANK[PADD[S[j]][PNEG[S[i]]]];if(r==1)s1+=key[j]*7+3;else if(r==2)s2+=key[j]*13+5;}key2[i]=key[i]*1000003+s1*31+s2;}
  // choose origin class: smallest class, tie -> smallest key
  int bestcnt=99;long bestkey=0;for(int i=0;i<k;i++){int c=0;for(int j=0;j<k;j++)if(key2[j]==key2[i])c++;if(c<bestcnt||(c==bestcnt&&key2[i]<bestkey)){bestcnt=c;bestkey=key2[i];}}
  unsigned char best[16],cur[16];int have=0;
  for(int oi=0;oi<k;oi++){if(key2[oi]!=bestkey)continue;int o=S[oi];
    // candidates t: points != o, choose class by (rank(t-o), key2[t]) smallest class
    long pk[16];int ok[16];for(int j=0;j<k;j++){int r=PRANK[PADD[S[j]][PNEG[o]]];ok[j]=r>0;pk[j]=r*100000000000L+ (key2[j]%100000000000L);}
    int bc=99;long bk=0;for(int j=0;j<k;j++){if(!ok[j])continue;int c=0;for(int l=0;l<k;l++)if(ok[l]&&pk[l]==pk[j])c++;if(c<bc||(c==bc&&pk[j]<bk)){bc=c;bk=pk[j];}}
    if(bc==99){ // all points equal o
      for(int j=0;j<k;j++)cur[j]=0; if(!have||memcmp(cur,best,k)<0){memcpy(best,cur,k);have=1;} continue;}
    int done_t[256]={0};
    for(int tj=0;tj<k;tj++){if(!ok[tj]||pk[tj]!=bk)continue;int t=PADD[S[tj]][PNEG[o]];if(done_t[t])continue;done_t[t]=1;
      int r=PRANK[t];unsigned char*h=LPERM+(size_t)HT[t]*P;int T[16];for(int j=0;j<k;j++)T[j]=h[PADD[S[j]][PNEG[o]]];
      for(int si=0;si<NSTAB[r];si++){unsigned char*s=LPERM+(size_t)STABL[r][si]*P;for(int j=0;j<k;j++)cur[j]=s[T[j]];sort_small(cur,k);
        if(!have||memcmp(cur,best,k)<0){memcpy(best,cur,k);have=1;}}}}
  memcpy(out,best,k);
}
static int dominates(const int*S,int k){u64 c[4]={0};for(int i=0;i<k;i++)for(int w=0;w<W2;w++)c[w]|=BALL[S[i]][w];for(int w=0;w<W2;w++)if(c[w]!=FULLB[w])return 0;return 1;}
#endif
