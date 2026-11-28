// hypcheck.c -- for a set D in M_3(F_4) (given as 9-digit base-4 strings row-major), print number of uncovered X
// in each hyperplane X_33 = s.   usage: hypcheck d1 d2 ...   (each d as 9 chars 0..3; F4: 0,1,w=2,w^2=3)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static const int M4[4][4]={{0,0,0,0},{0,1,2,3},{0,2,3,1},{0,3,1,2}};
static int det3(const int*a){
  int t1=M4[a[4]][a[8]]^M4[a[5]][a[7]], t2=M4[a[3]][a[8]]^M4[a[5]][a[6]], t3=M4[a[3]][a[7]]^M4[a[4]][a[6]];
  return M4[a[0]][t1]^M4[a[1]][t2]^M4[a[2]][t3];}
int main(int argc,char**argv){int m=argc-1;int D[16][9];
  for(int i=0;i<m;i++)for(int j=0;j<9;j++)D[i][j]=argv[i+1][j]-'0';
  long unc[4]={0};
  for(long X=0;X<262144;X++){int x[9];long t=X;for(int j=8;j>=0;j--){x[j]=t&3;t>>=2;}
    int cov=0;for(int i=0;i<m&&!cov;i++){int a[9];for(int j=0;j<9;j++)a[j]=x[j]^D[i][j];if(det3(a)==0)cov=1;}
    if(!cov)unc[x[8]]++;}
  printf("uncovered by X_33: %ld %ld %ld %ld  total %ld\n",unc[0],unc[1],unc[2],unc[3],unc[0]+unc[1]+unc[2]+unc[3]);}
