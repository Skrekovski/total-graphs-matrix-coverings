// chk4.c -- exhaustive covering search for M_n(F_3), n=2,3 (written independently of program_A/cov.c).
// Usage: chk4 n m R ngen [orb_lo orb_hi]
//   searches all m-sets D (d1=0, d2=A_R=diag(I_R,0)) whose pairwise differences all have rank <= R,
//   with det(X+d)=0 for some d in D, for every X.  d3 = representative of an orbit of a subgroup H
//   of the setwise stabiliser of {0,A_R}.  Orbits are numbered 0..norb-1 (only the admissible ones);
//   optional orb_lo..orb_hi restricts to a slice (for splitting over 2 cores).
// Env NOSYM=1: no orbit reduction for d3 (all admissible x).  NOEXCL=1: no branch exclusion.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
typedef uint64_t u64;
int n,m,NN,N,W,R; unsigned char *E; unsigned char *rk; u64 *B; int *NEG; u64 *RK; // RK: rank<=R bitset (only used for R<n-1)
static int pw[10]; int NOEXCL=0;
int det(const unsigned char*a){int d; if(n==2) d=a[0]*a[3]-a[1]*a[2]; else
 d=a[0]*(a[4]*a[8]-a[5]*a[7])-a[1]*(a[3]*a[8]-a[5]*a[6])+a[2]*(a[3]*a[7]-a[4]*a[6]); return ((d%3)+3)%3;}
int rank_(const unsigned char*a0){int a[3][3];for(int i=0;i<n;i++)for(int j=0;j<n;j++)a[i][j]=a0[i*n+j];int r=0;
 for(int c=0;c<n&&r<n;c++){int p=-1;for(int i=r;i<n;i++)if(a[i][c]){p=i;break;}if(p<0)continue;
  for(int j=0;j<n;j++){int t=a[r][j];a[r][j]=a[p][j];a[p][j]=t;}int iv=a[r][c];
  for(int j=0;j<n;j++)a[r][j]=a[r][j]*iv%3;for(int i=0;i<n;i++)if(i!=r&&a[i][c]){int f=a[i][c];for(int j=0;j<n;j++)a[i][j]=((a[i][j]-f*a[r][j])%3+3)%3;}r++;}return r;}
int idx(const unsigned char*a){int s=0;for(int i=0;i<NN;i++)s+=a[i]*pw[i];return s;}
int addi(int x,int y){unsigned char t[9];for(int i=0;i<NN;i++)t[i]=(E[x*NN+i]+E[y*NN+i])%3;return idx(t);}
int subi(int x,int y){unsigned char t[9];for(int i=0;i<NN;i++)t[i]=(E[x*NN+i]+3-E[y*NN+i])%3;return idx(t);}
void mul(const unsigned char*a,const unsigned char*b,unsigned char*c){for(int i=0;i<n;i++)for(int j=0;j<n;j++){int s=0;for(int k=0;k<n;k++)s+=a[i*n+k]*b[k*n+j];c[i*n+j]=s%3;}}
#define GET(bs,i) ((bs[(i)>>6]>>((i)&63))&1)
long long nodes=0,lastcalls=0,found=0; int D[12];
// allowed-set update when d is added: {d' : rank(d'-d)<=R}
void allowupd(int d,u64*al){
 if(R==n) return;
 if(R==n-1){const u64*b=B+(size_t)NEG[d]*W; for(int w=0;w<W;w++) al[w]&=b[w]; return;} // d'-d singular <=> det(d'+(-d))=0
 for(int w=0;w<W;w++){u64 c=al[w];while(c){int x=w*64+__builtin_ctzll(c);c&=c-1; if(rk[subi(x,d)]>R) al[w]&=~(1ULL<<(x&63));}}}
// independent verification of a found set: direct determinant evaluation
int verify(int k){unsigned char t[9]; for(int x=0;x<N;x++){int ok=0;for(int i=0;i<k&&!ok;i++){for(int j=0;j<NN;j++)t[j]=(E[x*NN+j]+E[D[i]*NN+j])%3; if(det(t)==0) ok=1;} if(!ok) return 0;} return 1;}
void report(int k){found++; if(getenv("DUMP")){printf("SET");for(int i=0;i<k;i++)printf(" %d",D[i]);printf("\n");} if(found<=5){printf("FOUND (verify=%d):",verify(k));for(int i=0;i<k;i++)printf(" %d",D[i]);printf("\n");fflush(stdout);} if(getenv("STOP")){printf("STOP after first covering\n");exit(0);}}
// last element: candidates = allow & AND_{x in U} B[x]
void last(int k,const u64*U,const u64*allow){
 lastcalls++;
 static u64 C[400]; static int nzw[400]; int nn=0;
 int x0=-1; for(int w=0;w<W;w++) if(U[w]){x0=w*64+__builtin_ctzll(U[w]);break;}
 if(x0<0){report(k);return;}
 const u64*b0=B+(size_t)x0*W; for(int w=0;w<W;w++){C[w]=allow[w]&b0[w]; if(C[w]) nzw[nn++]=w;}
 for(int w=0;w<W && nn;w++){u64 u=U[w]; while(u && nn){int x=w*64+__builtin_ctzll(u);u&=u-1; if(x==x0) continue;
   const u64*bx=B+(size_t)x*W; int j=0; for(int t=0;t<nn;t++){int v=nzw[t]; C[v]&=bx[v]; if(C[v]) nzw[j++]=v;} nn=j;}}
 for(int t=0;t<nn;t++){u64 c=C[nzw[t]]; while(c){int d=nzw[t]*64+__builtin_ctzll(c);c&=c-1; D[k]=d; report(k+1);}}}
void dfs(int k,const u64*U,const u64*allow){
 nodes++;
 if(k==m){int e=1;for(int w=0;w<W;w++)if(U[w])e=0;if(e)report(k);return;}
 if(m-k==1){last(k,U,allow);return;}
 int first=-1; for(int w=0;w<W;w++) if(U[w]){first=w*64+__builtin_ctzll(U[w]);break;}
 if(first<0){report(k);return;}
 int X=first;
 if(R<n){int best=1<<30,cnt=0; for(int w=0;w<W&&cnt<64;w++){u64 u=U[w];while(u&&cnt<64){int x=w*64+__builtin_ctzll(u);u&=u-1;cnt++;
   int c=0;const u64*bx=B+(size_t)x*W;for(int v=0;v<W;v++)c+=__builtin_popcountll(bx[v]&allow[v]); if(c<best){best=c;X=x;}}}}
 const u64*bx=B+(size_t)X*W;
 u64 *U2=malloc(W*8),*A2=malloc(W*8),*al=malloc(W*8);
 memcpy(al,allow,W*8); // running allow with exclusion of already-tried candidates
 for(int w=0;w<W;w++){u64 c=bx[w]&allow[w];while(c){int d=w*64+__builtin_ctzll(c);c&=c-1;const u64*bd=B+(size_t)d*W;
   for(int v=0;v<W;v++)U2[v]=U[v]&~bd[v];
   memcpy(A2,al,W*8); allowupd(d,A2);
   D[k]=d; dfs(k+1,U2,A2);
   if(!NOEXCL) al[w]&=~(1ULL<<(d&63));}}
 free(U2);free(A2);free(al);}
int main(int argc,char**argv){n=atoi(argv[1]);m=atoi(argv[2]);R=atoi(argv[3]);int ngen=atoi(argv[4]);
 int olo=argc>5?atoi(argv[5]):0, ohi=argc>6?atoi(argv[6]):1<<30; NOEXCL=getenv("NOEXCL")!=0;
 NN=n*n;N=1;for(int i=0;i<NN;i++){pw[NN-1-i]=N;N*=3;}W=(N+63)/64; srand(12345);
 E=malloc(N*NN);rk=malloc(N);NEG=malloc(N*sizeof(int));
 for(int x=0;x<N;x++){int s=x;for(int i=0;i<NN;i++){E[x*NN+i]=(s/pw[i])%3;}rk[x]=rank_(E+x*NN);}
 for(int x=0;x<N;x++){unsigned char t[9];for(int i=0;i<NN;i++)t[i]=(3-E[x*NN+i])%3;NEG[x]=idx(t);}
 B=calloc((size_t)N*W,8); int sing=0;
 for(int d=0;d<N;d++)for(int x=0;x<N;x++){if(det(E+addi(x,d)*NN)==0){B[(size_t)d*W+(x>>6)]|=1ULL<<(x&63);}}
 for(int x=0;x<N;x++){if(det(E+x*NN)==0)sing++; if((det(E+x*NN)==0)!=(rk[x]<n)){printf("rank/det mismatch\n");return 1;}}
 printf("n=%d m=%d R=%d N=%d singular=%d\n",n,m,R,N,sing);
 for(int a=0;a<N;a+=7)for(int b=0;b<N;b+=13) if(GET((B+(size_t)a*W),b)!=GET((B+(size_t)b*W),a)){printf("asym!\n");return 1;}
 int *GL=malloc(N*sizeof(int)),ngl=0;for(int x=0;x<N;x++)if(rk[x]==n)GL[ngl++]=x;
 unsigned char A[9]={0};for(int i=0;i<R;i++)A[i*n+i]=1;int Aidx=idx(A);
 int *par=malloc(N*sizeof(int));for(int x=0;x<N;x++)par[x]=x;
 #define FIND(x) ({int _x=(x);while(par[_x]!=_x){par[_x]=par[par[_x]];_x=par[_x];} _x;})
 #define UNION(x,y) do{int _a=FIND(x),_b=FIND(y);if(_a!=_b)par[_a]=_b;}while(0)
 // H generated by: (P,Q) with P A Q = A (X->PXQ), transpose, X->A-X.  All fix {0,A} setwise and preserve
 // ranks of differences and the covering property.
 int got=0; long tries=0;
 while(got<ngen && tries<200000000L){tries++;int P=GL[rand()%ngl],Q=GL[rand()%ngl];unsigned char t[9],u[9];
   if(R==n){for(int j=0;j<ngl;j++){mul(E+P*NN,E+GL[j]*NN,t);if(idx(t)==Aidx){Q=GL[j];break;}}}
   mul(E+P*NN,A,t);mul(t,E+Q*NN,u);if(idx(u)!=Aidx)continue; got++;
   for(int x=0;x<N;x++){mul(E+P*NN,E+x*NN,t);mul(t,E+Q*NN,u);UNION(x,idx(u));}}
 for(int x=0;x<N;x++){unsigned char t[9];for(int i=0;i<n;i++)for(int j=0;j<n;j++)t[j*n+i]=E[x*NN+i*n+j];UNION(x,idx(t));UNION(x,subi(Aidx,x));}
 int nadm=0, *reps=malloc(N*sizeof(int)), *osz=calloc(N,sizeof(int));
 for(int x=0;x<N;x++) osz[FIND(x)]++;
 for(int x=0;x<N;x++){ if(getenv("NOSYM")==0 && FIND(x)!=x) continue;
   if(x==0||x==Aidx) continue; if(rk[x]>R||rk[subi(x,Aidx)]>R) continue; reps[nadm++]=x;}
 printf("gens=%d tries=%ld admissible d3 reps=%d\n",got,tries,nadm);fflush(stdout);
 u64*U=malloc(W*8),*al=malloc(W*8);
 time_t T0=time(0);
 for(int o=0;o<nadm;o++){ if(o<olo||o>ohi) continue; int x=reps[o]; long long f0=found,n0=nodes,l0=lastcalls; time_t t0=time(0);
   for(int w=0;w<W;w++)U[w]=~(B[w]|B[(size_t)Aidx*W+w]|B[(size_t)x*W+w]);
   if(N%64)U[W-1]&=(1ULL<<(N%64))-1;
   for(int w=0;w<W;w++)al[w]=~0ULL; if(N%64)al[W-1]&=(1ULL<<(N%64))-1;
   allowupd(0,al);allowupd(Aidx,al);allowupd(x,al);
   D[0]=0;D[1]=Aidx;D[2]=x; dfs(3,U,al);
   printf("orbit %d rep=%d rank=%d size=%d: found=%lld nodes=%lld lastcalls=%lld time=%lds\n",o,x,rk[x],osz[FIND(x)],found-f0,nodes-n0,lastcalls-l0,(long)(time(0)-t0));fflush(stdout);}
 printf("DONE n=%d m=%d R=%d orbits %d..%d: TOTAL found=%lld nodes=%lld time=%lds\n",n,m,R,olo,ohi<nadm-1?ohi:nadm-1,found,nodes,(long)(time(0)-T0));return 0;}
