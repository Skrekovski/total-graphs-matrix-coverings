// m2orbcheck.c -- validation of m2class output: (a) canonical form invariance under random group elements,
// (b) orbit-stabiliser sum  sum_orbits |G|/|Stab(S)|  (to compare with the number of dominating k-sets from m2count).
// usage: m2orbcheck q file
#include "m2lib.h"
int main(int argc,char**argv){field_init(atoi(argv[1]));group_init();FILE*f=fopen(argv[2],"r");
  int k;long double tot=0;int nrep=0;srand(7);
  while(fscanf(f,"%d",&k)==1){int S[16];for(int i=0;i<k;i++)fscanf(f,"%d",&S[i]);nrep++;
    unsigned char c0[16],c1[16];canon(S,k,c0);
    for(int t=0;t<50;t++){int g=rand()%NL,z=rand()%P;int T[16];for(int i=0;i<k;i++)T[i]=PADD[LPERM[(size_t)g*P+S[i]]][z];
      canon(T,k,c1);if(memcmp(c0,c1,k)){printf("CANON NOT INVARIANT rep %d\n",nrep);return 1;}}
    // stabiliser: translations z and g in L with g(S)+z = S (as multisets)
    int cntS[256]={0};for(int i=0;i<k;i++)cntS[S[i]]++;
    long stab=0;
    for(int g=0;g<NL;g++){unsigned char*pm=LPERM+(size_t)g*P;
      for(int z=0;z<P;z++){int c[256];int ok=1;memcpy(c,cntS,sizeof c);
        for(int i=0;i<k;i++){int y=PADD[pm[S[i]]][z];if(--c[y]<0){ok=0;break;}} if(ok)stab++;}}
    tot+=(long double)NL*P/stab;}
  printf("reps=%d  sum |G|/|Stab| = %.0Lf  (|G|=%d)\n",nrep,tot,NL*P);}
