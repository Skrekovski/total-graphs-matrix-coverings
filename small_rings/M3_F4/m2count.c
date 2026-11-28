// m2count.c -- count dominating k-sets (rank-distance <= 1 coverings) of M_2(F_q) containing 0.
// usage: m2count q k
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef uint64_t u64;
static int q,P,W; static int ADD[4][4],MUL[4][4],NEGF[4];
static u64 BALL[256][4];
static int k;
static long double cnt=0;
static long double binom(int n,int r){if(r<0||r>n)return 0;long double b=1;for(int i=0;i<r;i++)b=b*(n-i)/(i+1);return b;}
static int popc(const u64*a){int c=0;for(int v=0;v<W;v++)c+=__builtin_popcountll(a[v]);return c;}
static void dfs(int depth,const u64*U,const u64*AL){
  int e=1;for(int v=0;v<W;v++)if(U[v])e=0;
  if(e){cnt+=binom(popc(AL),k-depth);return;}
  if(depth==k)return;
  int x=-1,best=1<<30;
  for(int v=0;v<W;v++){u64 u=U[v];while(u){int y=v*64+__builtin_ctzll(u);u&=u-1;int c=0;for(int w=0;w<W;w++)c+=__builtin_popcountll(AL[w]&BALL[y][w]);if(c<best){best=c;x=y;}}}
  u64 al[4];memcpy(al,AL,sizeof al);
  for(int v=0;v<W;v++){u64 c=AL[v]&BALL[x][v];while(c){int d=v*64+__builtin_ctzll(c);c&=c-1;
    al[d>>6]&=~(1ULL<<(d&63));u64 U2[4];for(int w=0;w<W;w++)U2[w]=U[w]&~BALL[d][w];dfs(depth+1,U2,al);}}}
int main(int argc,char**argv){q=atoi(argv[1]);k=atoi(argv[2]);
  for(int a=0;a<q;a++)for(int b=0;b<q;b++){if(q==3){ADD[a][b]=(a+b)%3;MUL[a][b]=a*b%3;}else{ADD[a][b]=a^b;static const int M4[4][4]={{0,0,0,0},{0,1,2,3},{0,2,3,1},{0,3,1,2}};MUL[a][b]=q==2?(a&b):M4[a][b];}}
  for(int a=0;a<q;a++)for(int b=0;b<q;b++)if(ADD[a][b]==0)NEGF[a]=b;
  P=q*q*q*q;W=(P+63)/64;
  for(int x=0;x<P;x++)for(int y=0;y<P;y++){int e[4];for(int i=0,s=1;i<4;i++,s*=q)e[i]=ADD[(x/s)%q][NEGF[(y/s)%q]];
    int det=ADD[MUL[e[0]][e[3]]][NEGF[MUL[e[1]][e[2]]]];if(det==0)BALL[x][y>>6]|=1ULL<<(y&63);}
  u64 U[4]={0},AL[4]={0};for(int x=0;x<P;x++){U[x>>6]|=1ULL<<(x&63);AL[x>>6]|=1ULL<<(x&63);}
  for(int w=0;w<W;w++)U[w]&=~BALL[0][w];AL[0]&=~1ULL;
  dfs(1,U,AL);
  printf("q=%d k=%d: dominating k-sets containing 0: %.0Lf ; total k-sets: %.6Lg ; ball size %d\n",q,k,cnt,cnt*P/k,popc(BALL[0]));
}
