// obnf.c -- exhaustive search for coverings of M_3(F_q) with m <= 3(q-1) members, in the "slice normal form".
//
// Normal form (see README.md).  Let D cover M_3(F_q), |D| = m <= 3(q-1).  By Jamison's theorem the
// m points D e_3 miss an affine plane of F_q^3; after X -> PXQ + C we may assume every member d has corner d_33 != 0.
// Write d = [[A, c],[r, t]] (A 2x2, c column, r row, t != 0) and put
//      u = 1/t,  gamma = c/t,  rho = r/t,  sigma = c r / t - A          (a bijection d <-> (sigma, gamma, rho, u)).
// For X = [[Z, x],[y, 0]] (the hyperplane X_33 = 0, 256 "cosets" (x,y) of 256 matrices Z each)
//      det(X + d) = t det(Z - P_d(x,y)),   P_d(x,y) = sigma + gamma y + x rho + u x y.
// So in every coset (x,y) the points {P_d(x,y)} must dominate M_2(F_q) (every Z has some P with rank(Z-P) <= 1).
// The base coset (0,0) gives the "sigma-configuration" {sigma_d}: a dominating m-multiset of M_2(F_q); it is taken up to
// the symmetry group of M_2 (which lifts to symmetries preserving the normal form).  Further normalisation (shifts
// gamma -> gamma+g, rho -> rho+h, scaling of t, all lifting to X -> PXQ): member 0 has (rho,gamma,u) = (0,0,1).
// Stage R: all rho-vectors with {sigma_d + x rho_d} dominating for every x (cosets (x,0)).
// Stage G: all gamma-vectors with {sigma_d + gamma_d y} dominating for every y (cosets (0,y)).
// Stage J: joint DFS over members choosing (rho,gamma,u) consistent with both lists, checking the mixed cosets (x,y) and
//          finally the whole of M_3(F_q) (all q^9 matrices, so the result does not depend on any of the reductions
//          being sharp: every reported covering is verified, and every pruning step is a necessary condition).
//
// usage: obnf q m cfgfile [first last]      cfgfile lines: "m s_1 ... s_m" (sigma-configurations, multisets)
// env:   STAR=1  reject (as a final filter and as pruning in stage J) sets containing a q-star (star theorem; not used for the results m <= 8, off by default)
//        MAXMERGE=k  override the merge budget (default m - kappa_2, which follows from the slice lemma + kappa_2)
#include "m2lib.h"
static int m,KAPPA2,MB;
static int SIG[16];
// ---------- M_3 ----------
static int N3,W3; static unsigned char *E3; static u64 *S3,*SL3; static int CH2;
static int pw3[9];
static int det3(const int*a){int t1=FSUB[FMUL[a[4]][a[8]]][FMUL[a[5]][a[7]]],t2=FSUB[FMUL[a[3]][a[8]]][FMUL[a[5]][a[6]]],t3=FSUB[FMUL[a[3]][a[7]]][FMUL[a[4]][a[6]]];
  return FADD[FSUB[FMUL[a[0]][t1]][FMUL[a[1]][t2]]][FMUL[a[2]][t3]];}
static int idx3(const int*a){int s=0;for(int i=0;i<9;i++)s+=a[i]*pw3[i];return s;}
static void m3_init(void){N3=1;for(int i=0;i<9;i++){pw3[i]=N3;N3*=q;}W3=(N3+63)/64;CH2=(q%2==0);
  E3=malloc((size_t)N3*9);S3=calloc(W3,8);
  for(int x=0;x<N3;x++){int a[9];for(int i=0;i<9;i++){a[i]=(x/pw3[i])%q;E3[(size_t)x*9+i]=a[i];}if(det3(a)==0)S3[x>>6]|=1ULL<<(x&63);}
  if(CH2){SL3=calloc((size_t)64*W3,8);int L=N3<64?N3:64;for(int l=0;l<L;l++)for(int x=0;x<N3;x++)if((S3[(x^l)>>6]>>((x^l)&63))&1)SL3[(size_t)l*W3+(x>>6)]|=1ULL<<(x&63);}}
// ball of d: {X : det(X+d)=0}
static void ball3(int d,u64*out){
  if(CH2){for(int w=0;w<W3;w++)out[w]=SL3[(size_t)(d&63)*W3+(w^(d>>6))];return;}
  memset(out,0,W3*8);const unsigned char*e=E3+(size_t)d*9;
  for(int x=0;x<N3;x++){int a[9];const unsigned char*f=E3+(size_t)x*9;for(int i=0;i<9;i++)a[i]=FADD[f[i]][e[i]];if(det3(a)==0)out[x>>6]|=1ULL<<(x&63);}}
// member from parameters
static int member(int sig,int rho,int gam,int u){int t=FINV[u];
  int g0=gam%q,g1=gam/q,r0=rho%q,r1=rho/q;
  int A=PADD[PSCAL[t][OUTER[gam][rho]]][PNEG[sig]];
  int a[9]={pe(A,0),pe(A,1),FMUL[t][g0], pe(A,2),pe(A,3),FMUL[t][g1], FMUL[t][r0],FMUL[t][r1],t};
  return idx3(a);}
static int verify3(const int*D,int k){ // brute force with determinants
  for(int x=0;x<N3;x++){int ok=0;const unsigned char*f=E3+(size_t)x*9;for(int i=0;i<k&&!ok;i++){const unsigned char*e=E3+(size_t)D[i]*9;int a[9];for(int j=0;j<9;j++)a[j]=FADD[f[j]][e[j]];if(det3(a)==0)ok=1;}if(!ok)return 0;}return 1;}
// q-star test: members c, c + f_i a^T (i=1..q-1, common a, f_i distinct nonzero), or transposed.  i.e. q members whose differences to c
// are rank one with a common row space (or common column space).
static int rk3(int d){const unsigned char*e=E3+(size_t)d*9;int a[9];for(int i=0;i<9;i++)a[i]=e[i];
  // rank over F_q
  int r=0;for(int c=0;c<3&&r<3;c++){int p=-1;for(int i=r;i<3;i++)if(a[i*3+c]){p=i;break;}if(p<0)continue;for(int j=0;j<3;j++){int t=a[r*3+j];a[r*3+j]=a[p*3+j];a[p*3+j]=t;}
    int iv=FINV[a[r*3+c]];for(int j=0;j<3;j++)a[r*3+j]=FMUL[a[r*3+j]][iv];for(int i=0;i<3;i++)if(i!=r&&a[i*3+c]){int f=a[i*3+c];for(int j=0;j<3;j++)a[i*3+j]=FSUB[a[i*3+j]][FMUL[f][a[r*3+j]]];}r++;}
  return r;}
static int dsub(int x,int y){const unsigned char*e=E3+(size_t)x*9,*f=E3+(size_t)y*9;int a[9];for(int i=0;i<9;i++)a[i]=FSUB[e[i]][f[i]];return idx3(a);}
static int projid(const int*v){int f=-1;for(int i=0;i<3;i++)if(v[i]){f=i;break;}int iv=FINV[v[f]];int id=0;for(int i=0;i<3;i++)id=id*q+FMUL[v[i]][iv];return id;}
static int has_star(const int*D,int k){
  for(int c=0;c<k;c++){int cntR[64]={0},cntC[64]={0};
    for(int j=0;j<k;j++){if(j==c)continue;int x=dsub(D[j],D[c]);if(rk3(x)!=1)continue;const unsigned char*e=E3+(size_t)x*9;
      int ri=-1,ci=-1;for(int i=0;i<3&&ri<0;i++)for(int jj=0;jj<3;jj++)if(e[i*3+jj]){ri=i;ci=jj;break;}
      int row[3],col[3];for(int jj=0;jj<3;jj++)row[jj]=e[ri*3+jj];for(int i=0;i<3;i++)col[i]=e[i*3+ci];
      if(++cntR[projid(row)]>=q-1)return 1; if(++cntC[projid(col)]>=q-1)return 1;}}
  return 0;}
// does the uncovered part (complement of cov) of a coset have a common dominator (i.e. can ONE more point finish it)?
static long long rem1pruned=0,reachpruned=0;static int REACHLEN=64,REACHMAX=96;
static int common_dom(const u64*cov){u64 I[4];for(int w=0;w<W2;w++)I[w]=FULLB[w];
  for(int w=0;w<W2;w++){u64 u=FULLB[w]&~cov[w];while(u){int z=w*64+__builtin_ctzll(u);u&=u-1;u64 nz=0;for(int v=0;v<W2;v++){I[v]&=BALL[z][v];nz|=I[v];}if(!nz)return 0;}}
  return 1;}
// ---------- stage R / G ----------
typedef struct{int n,cap;unsigned char*v;}List;
static void ladd(List*L,const int*a){if(L->n==L->cap){L->cap=L->cap?2*L->cap:1024;L->v=realloc(L->v,(size_t)L->cap*m);}for(int i=0;i<m;i++)L->v[(size_t)L->n*m+i]=a[i];L->n++;}
static int PT[16][16][16]; // PT[i][x][val] point of member i in coset x for value val
static u64 SUFR[17][16][4];
static int curv[16]; static u64 COVL[17][16][4]; static int PTS[16][16]; static long long nodesL;
static List *LOUT;
static void dfsL(int j){
  nodesL++;
  if(j==m){ladd(LOUT,curv);return;}
  for(int v=0;v<Q2;v++){
    if(j==0&&v)break;
    int ok=1;
    for(int x=1;x<Q2&&ok;x++){int p=PT[j][x][v];
      int merges=0;for(int i=0;i<j;i++)if(PTS[x][i]==p)merges++;
      // number of merges in coset x so far = (j+1) - distinct; recompute cheaply
      int dist=0;for(int i=0;i<=j;i++){int pi=(i==j)?p:PTS[x][i];int seen=0;for(int l=0;l<i;l++)if(PTS[x][l]==pi){seen=1;break;}if(!seen)dist++;}
      if(j+1-dist>MB)ok=0;(void)merges;
      for(int w=0;w<W2&&ok;w++){COVL[j+1][x][w]=COVL[j][x][w]|BALL[p][w];if((COVL[j+1][x][w]|SUFR[j+1][x][w])!=FULLB[w])ok=0;}}
    if(!ok)continue;
    if(j+1==m-1){for(int x=1;x<Q2;x++)if(!common_dom(COVL[j+1][x])){ok=0;break;}if(!ok)continue;}
    for(int x=1;x<Q2;x++)PTS[x][j]=PT[j][x][v];
    curv[j]=v;dfsL(j+1);}}
static void stageL(int transposed,List*out){
  for(int i=0;i<m;i++)for(int x=0;x<Q2;x++)for(int v=0;v<Q2;v++)PT[i][x][v]=PADD[SIG[i]][transposed?OUTER[v][x]:OUTER[x][v]];
  memset(SUFR,0,sizeof SUFR);
  for(int j=m-1;j>=0;j--)for(int x=0;x<Q2;x++){for(int w=0;w<W2;w++)SUFR[j][x][w]=SUFR[j+1][x][w];
    for(int v=0;v<Q2;v++){if(j==0&&v)break;for(int w=0;w<W2;w++)SUFR[j][x][w]|=BALL[PT[j][x][v]][w];}}
  for(int x=0;x<Q2;x++)for(int w=0;w<W2;w++)COVL[0][x][w]=0;
  out->n=0;LOUT=out;nodesL=0;dfsL(0);}
// ---- stage L, version 2: CSP with unit propagation (value masks per member) ----
static unsigned short COVM[16][16][256]; // COVM[i][x][Z] = values v of member i whose point sigma_i + x v dominates Z
static long long nodesL2;
static int L2_propagate(unsigned short*dom,const int*asg,u64 (*cov)[4]){
  for(int changed=1;changed;){changed=0;
    for(int x=1;x<Q2;x++)for(int w=0;w<W2;w++){u64 un=FULLB[w]&~cov[x][w];while(un){int z=w*64+__builtin_ctzll(un);un&=un-1;
      int cnt=0,li=-1;unsigned short lm=0;
      for(int i=0;i<m;i++){if(asg[i]>=0)continue;unsigned short sm=COVM[i][x][z]&dom[i];if(sm){cnt++;li=i;lm=sm;if(cnt>1)break;}}
      if(cnt==0)return 0;
      if(cnt==1&&dom[li]!=lm){dom[li]=lm;changed=1;}}}}
  return 1;}
static void dfsL2(unsigned short*dom,int*asg,u64 (*cov)[4],int nas){
  nodesL2++;
  if(nas==m){for(int x=1;x<Q2;x++)for(int w=0;w<W2;w++)if(cov[x][w]!=FULLB[w])return;int a[16];for(int i=0;i<m;i++)a[i]=asg[i];ladd(LOUT,a);return;}
  int bi=-1,bc=99;for(int i=0;i<m;i++)if(asg[i]<0){int c=__builtin_popcount(dom[i]);if(c<bc){bc=c;bi=i;}}
  if(bc==0)return;
  for(int v=0;v<Q2;v++){if(!(dom[bi]>>v&1))continue;
    // merge budget per coset
    int ok=1;
    for(int x=1;x<Q2&&ok;x++){int p=PT[bi][x][v];int pts[16],np=0;for(int i=0;i<m;i++)if(asg[i]>=0)pts[np++]=PT[i][x][asg[i]];pts[np++]=p;
      int dist=0;for(int a=0;a<np;a++){int seen=0;for(int b=0;b<a;b++)if(pts[b]==pts[a]){seen=1;break;}if(!seen)dist++;}if(np-dist>MB)ok=0;}
    if(!ok)continue;
    unsigned short d2[16];int a2[16];u64 c2[16][4];memcpy(d2,dom,sizeof d2);memcpy(a2,asg,sizeof a2);
    a2[bi]=v;d2[bi]=1<<v;for(int x=1;x<Q2;x++)for(int w=0;w<W2;w++)c2[x][w]=cov[x][w]|BALL[PT[bi][x][v]][w];
    if(!L2_propagate(d2,a2,c2))continue;
    dfsL2(d2,a2,c2,nas+1);}}
static void stageL2(int transposed,List*out){
  for(int i=0;i<m;i++)for(int x=0;x<Q2;x++)for(int v=0;v<Q2;v++)PT[i][x][v]=PADD[SIG[i]][transposed?OUTER[v][x]:OUTER[x][v]];
  for(int i=0;i<m;i++)for(int x=0;x<Q2;x++)for(int z=0;z<P;z++){unsigned short mk=0;for(int v=0;v<Q2;v++)if((BALL[PT[i][x][v]][z>>6]>>(z&63))&1)mk|=1<<v;COVM[i][x][z]=mk;}
  unsigned short dom[16];int asg[16];u64 cov[16][4];
  for(int i=0;i<m;i++){dom[i]=(unsigned short)((1u<<Q2)-1);asg[i]=-1;}
  memset(cov,0,sizeof cov);
  asg[0]=0;dom[0]=1;for(int x=1;x<Q2;x++)for(int w=0;w<W2;w++)cov[x][w]|=BALL[PT[0][x][0]][w];
  out->n=0;LOUT=out;nodesL2=0;
  if(L2_propagate(dom,asg,cov))dfsL2(dom,asg,cov,1);
  nodesL=nodesL2;}
static int cmpm(const void*a,const void*b){return memcmp(a,b,m);}
// ---------- stage J ----------
static List LR,LG; static int STAR=0;
static int NXY; static int XS[256],YS[256]; // mixed cosets
static int UQ[4]; static int NU;
static u64 COVJ[17][256][4],PRES[17][256][4];static int MC[17][256],CORD[256]; static int PJ[256][16];
static u64 *U3[17];static int U3OK[17];
static int rhoA[16],gamA[16],uA[16],DM[16];
static long long nodesJ=0,hyp0sols=0,fullsols=0,starrej=0;
static int stopfirst=0,NORANK1=0;static long long r1rej=0;
static void reportD(void){printf("COVERING (verify=%d star=%d):",verify3(DM,m),has_star(DM,m));for(int i=0;i<m;i++)printf(" %d",DM[i]);
  printf("  [sigma rho gamma u:");for(int i=0;i<m;i++)printf(" (%d,%d,%d,%d)",SIG[i],rhoA[i],gamA[i],UQ[uA[i]]);printf("]\n");fflush(stdout);}
static void dfsJ(int j,int rlo,int rhi,int glo,int ghi){
  nodesJ++;
  if(j==m){hyp0sols++;
    // full M_3 check at the leaf only: U = complement of the union of the m balls
    static u64 *Bt=0;if(!Bt)Bt=malloc(W3*8);
    int d0=1;while(d0<=m&&U3OK[d0])d0++;
    for(int d=d0;d<=m;d++){ball3(DM[d-1],Bt);for(int w=0;w<W3;w++)U3[d][w]=U3[d-1][w]&~Bt[w];U3OK[d]=1;}
    int e=1;for(int w=0;w<W3;w++)if(U3[m][w]){e=0;break;}
    if(e){if(STAR&&has_star(DM,m)){starrej++;return;}fullsols++;reportD();if(stopfirst)exit(0);}
    return;}
  // iterate rho groups
  for(int a=rlo;a<rhi;){int rv=LR.v[(size_t)a*m+j];int a2=a;while(a2<rhi&&LR.v[(size_t)a2*m+j]==rv)a2++;
    for(int b=glo;b<ghi;){int gv=LG.v[(size_t)b*m+j];int b2=b;while(b2<ghi&&LG.v[(size_t)b2*m+j]==gv)b2++;
      for(int ui=0;ui<NU;ui++){
        if(j==0&&ui)break;
        // duplicate sigma: distinct, ordered if both non-fixed
        int bad=0;for(int i=0;i<j&&!bad;i++)if(SIG[i]==SIG[j]){int ki=(rhoA[i]*Q2+gamA[i])*4+uA[i],kj=(rv*Q2+gv)*4+ui;if(ki==kj)bad=1;else if(i>0&&kj<ki)bad=1;}
        if(bad)continue;
        int u=UQ[ui];int ok=1;
        int last=(j==m-1);
        for(int ci=0;ci<NXY&&ok;ci++){int c=CORD[ci];int x=XS[c],y=YS[c];
          int p=PADD[PADD[SIG[j]][OUTER[gv][y]]][PADD[OUTER[x][rv]][PSCAL[u][OUTER[x][y]]]];
          int dup=(PRES[j][c][p>>6]>>(p&63))&1; int mc=MC[j][c]+dup;
          int bad2=(mc>MB);
          if(!bad2){MC[j+1][c]=mc;for(int w=0;w<W2;w++)PRES[j+1][c][w]=PRES[j][c][w];PRES[j+1][c][p>>6]|=1ULL<<(p&63);
            for(int w=0;w<W2;w++){COVJ[j+1][c][w]=COVJ[j][c][w]|BALL[p][w];if(last&&COVJ[j+1][c][w]!=FULLB[w])bad2=1;}}
          if(bad2){ok=0;if(ci){int t=CORD[ci];memmove(CORD+1,CORD,ci*sizeof(int));CORD[0]=t;}break;}}
        if(!ok)continue;
        if(j+1==m-1){for(int c=0;c<NXY;c++)if(!common_dom(COVJ[j+1][c])){ok=0;rem1pruned++;break;}if(!ok)continue;}
        if(j+1<m-1&&(a2-a)<=REACHLEN&&(b2-b)<=REACHLEN){ // reach test with the candidates still allowed by both lists
          int nm=0;int rm[16],gm[16];
          for(int jj=j+1;jj<m;jj++){rm[jj]=0;gm[jj]=0;for(int t=a;t<a2;t++)rm[jj]|=1<<LR.v[(size_t)t*m+jj];for(int t=b;t<b2;t++)gm[jj]|=1<<LG.v[(size_t)t*m+jj];
            nm+=__builtin_popcount(rm[jj])*__builtin_popcount(gm[jj]);}
          if(nm*NU<=REACHMAX){
            for(int ci=0;ci<NXY&&ok;ci++){int c=CORD[ci];int x=XS[c],y=YS[c];u64 R[4];for(int w=0;w<W2;w++)R[w]=COVJ[j+1][c][w];
              for(int jj=j+1;jj<m;jj++)for(int r2=0;r2<Q2;r2++)if(rm[jj]>>r2&1)for(int g2=0;g2<Q2;g2++)if(gm[jj]>>g2&1)for(int u2=0;u2<NU;u2++){
                int p=PADD[PADD[SIG[jj]][OUTER[g2][y]]][PADD[OUTER[x][r2]][PSCAL[UQ[u2]][OUTER[x][y]]]];for(int w=0;w<W2;w++)R[w]|=BALL[p][w];}
              for(int w=0;w<W2;w++)if(R[w]!=FULLB[w]){ok=0;reachpruned++;if(ci){int t=CORD[ci];memmove(CORD+1,CORD,ci*sizeof(int));CORD[0]=t;}break;}}
            if(!ok)continue;}}
        rhoA[j]=rv;gamA[j]=gv;uA[j]=ui;DM[j]=member(SIG[j],rv,gv,u);for(int d=j+1;d<=m;d++)U3OK[d]=0;
        if(NORANK1){int bd=0;for(int i=0;i<j;i++)if(rk3(dsub(DM[j],DM[i]))<=1){bd=1;break;}if(bd){r1rej++;continue;}}
        // full M_3 coverage
        if(STAR&&has_star(DM,j+1)){starrej++;continue;}
        dfsJ(j+1,a,a2,b,b2);}
      b=b2;}
    a=a2;}}
int main(int argc,char**argv){
  field_init(atoi(argv[1]));m=atoi(argv[2]);const char*cf=argv[3];int first=argc>4?atoi(argv[4]):0,last=argc>5?atoi(argv[5]):1<<30;
  KAPPA2=2*q-1; MB=m-KAPPA2; if(getenv("MAXMERGE"))MB=atoi(getenv("MAXMERGE")); STAR=getenv("STAR")!=0; stopfirst=getenv("STOP")!=0;NORANK1=getenv("NORANK1")!=0;if(getenv("REACHLEN"))REACHLEN=atoi(getenv("REACHLEN"));if(getenv("REACHMAX"))REACHMAX=atoi(getenv("REACHMAX"));
  m3_init();
  NU=0;for(int a=1;a<q;a++)UQ[NU++]=a; // u=1 first
  NXY=0;for(int x=1;x<Q2;x++)for(int y=1;y<Q2;y++){XS[NXY]=x;YS[NXY]=y;NXY++;}
  for(int i=0;i<=16;i++)U3[i]=malloc(W3*8);
  printf("obnf q=%d m=%d kappa2=%d mergebudget=%d STAR=%d NORANK1=%d cfg=%s range %d..%d\n",q,m,KAPPA2,MB,STAR,NORANK1,cf,first,last);fflush(stdout);
  FILE*f=fopen(cf,"r");if(!f){printf("no cfg\n");return 1;}
  int k,ci=-1;double T0=now();long long totJ=0,totH=0,totF=0;
  while(fscanf(f,"%d",&k)==1){int s[16];for(int i=0;i<k;i++)fscanf(f,"%d",&s[i]);ci++;if(k!=m){printf("cfg size mismatch\n");return 1;}
    if(ci<first||ci>last)continue;
    double t0=now();memcpy(SIG,s,sizeof s);
    if(!dominates(SIG,m)){printf("cfg %d not dominating\n",ci);return 1;}
    if(getenv("OLDL")){stageL(0,&LR);}else stageL2(0,&LR);long long nR=nodesL;if(getenv("OLDL"))stageL(1,&LG);else stageL2(1,&LG);long long nG=nodesL;
    { // reorder members 1..m-1: fewest distinct (rho) x (gamma) values first
      int perm[16],cnt[16];perm[0]=0;cnt[0]=0;
      for(int j=1;j<m;j++){int mr=0,mg=0;for(int t=0;t<LR.n;t++)mr|=1<<LR.v[(size_t)t*m+j];for(int t=0;t<LG.n;t++)mg|=1<<LG.v[(size_t)t*m+j];
        cnt[j]=__builtin_popcount(mr)*__builtin_popcount(mg);perm[j]=j;}
      if(!getenv("NOREORDER"))for(int i=1;i<m;i++)for(int j=i+1;j<m;j++)if(cnt[perm[j]]<cnt[perm[i]]){int t=perm[i];perm[i]=perm[j];perm[j]=t;}
      int s2[16];for(int j=0;j<m;j++)s2[j]=SIG[perm[j]];memcpy(SIG,s2,sizeof s2);
      unsigned char tmp[16];
      for(int t=0;t<LR.n;t++){for(int j=0;j<m;j++)tmp[j]=LR.v[(size_t)t*m+perm[j]];memcpy(LR.v+(size_t)t*m,tmp,m);}
      for(int t=0;t<LG.n;t++){for(int j=0;j<m;j++)tmp[j]=LG.v[(size_t)t*m+perm[j]];memcpy(LG.v+(size_t)t*m,tmp,m);}
    }
    qsort(LR.v,LR.n,m,cmpm);qsort(LG.v,LG.n,m,cmpm);
    double t1=now();
    for(int c=0;c<NXY;c++){CORD[c]=c;MC[0][c]=0;for(int w=0;w<W2;w++){COVJ[0][c][w]=0;PRES[0][c][w]=0;}}
    // U3[0] = everything
    for(int w=0;w<W3;w++)U3[0][w]=~0ULL;if(N3%64)U3[0][W3-1]&=(1ULL<<(N3%64))-1;
    nodesJ=0;hyp0sols=0;long long f0=fullsols;memset(U3OK,0,sizeof U3OK);
    if(LR.n&&LG.n&&!getenv("ONLYL"))dfsJ(0,0,LR.n,0,LG.n);
    totJ+=nodesJ;totH+=hyp0sols;totF+=fullsols-f0;
    printf("cfg %d [",ci);for(int i=0;i<m;i++)printf("%s%d",i?" ":"",SIG[i]);
    printf("] R:%d(%lld nodes) G:%d(%lld) J:%lld nodes, hyp0-solutions %lld, coverings %lld  time %.2f+%.2fs\n",LR.n,nR,LG.n,nG,nodesJ,hyp0sols,fullsols-f0,t1-t0,now()-t1);fflush(stdout);}
  printf("DONE q=%d m=%d cfgs %d..%d: J-nodes %lld hyp0-solutions %lld coverings %lld star-rejected %lld rank1-rejected %lld time %.1fs\n",q,m,first,ci<last?ci:last,totJ,totH,totF,starrej,r1rej,now()-T0);
}
