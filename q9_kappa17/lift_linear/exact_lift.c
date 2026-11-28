/* Exhaust all projective points in the normalized second-column linear space.
 * Each rejection is by an actual uncovered matrix, not a geometric relaxation.
 * Field F_9 = F_3[i], i^2=-1; matches existing input files.
 */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
typedef struct {uint64_t lo,hi;} Bits;
int A[9][9],M[9][9],N[9],S[9][9];
int p[32][2],base[64][64],b[64],dim,m;
int dirs[10][2],normal[81][32];
Bits line[10][9];
unsigned long long tested,failed[81],found;
char name[100];
int dot(int d,int x,int y){return A[M[dirs[d][0]][x]][M[dirs[d][1]][y]];}
void prepare(void){
  for(int x=0;x<9;x++)for(int y=0;y<9;y++){
    int k=9*x+y;
    for(int j=0;j<m;j++){
      int u=S[p[j][0]][x],v=S[p[j][1]][y],d=-1;
      for(int h=0;h<10;h++)if(dot(h,u,v)==0){d=h;break;}
      normal[k][j]=d;
    }
  }
}
int occupied(int x,int y){for(int j=0;j<m;j++)if(p[j][0]==x&&p[j][1]==y)return 1;return 0;}
void test(void){
  tested++;
  for(int x=0;x<9;x++)for(int y=0;y<9;y++){
    if(occupied(x,y))continue;
    int k=9*x+y;Bits cov={0,0};
    for(int j=0;j<m;j++){
      int d=normal[k][j],c=dot(d,b[2*j],b[2*j+1]);
      cov.lo|=line[d][c].lo;cov.hi|=line[d][c].hi;
    }
    if(cov.lo!=UINT64_MAX || cov.hi!=((1ULL<<17)-1)){failed[k]++;return;}
  }
  found++;
  printf("COVERING %s:",name);
  for(int j=0;j<m;j++)printf(" (%d,%d,%d,%d)",p[j][0],b[2*j],p[j][1],b[2*j+1]);
  puts("");fflush(stdout);
}
void enumerate(int j){
  if(j==dim){test();return;}
  int old[64];memcpy(old,b,sizeof(b));
  for(int c=0;c<9;c++){
    for(int k=0;k<2*m;k++)b[k]=A[old[k]][M[c][base[j][k]]];
    enumerate(j+1);
  }
  memcpy(b,old,sizeof(b));
}
int main(int argc,char**argv){
  if(argc!=2)return 2;
  for(int a=0;a<9;a++)for(int b=0;b<9;b++){
    A[a][b]=((a%3+b%3)%3)+3*((a/3+b/3)%3);
    M[a][b]=((a%3*(b%3)-(a/3)*(b/3)+9)%3)+3*((a%3*(b/3)+(a/3)*(b%3))%3);
  }
  for(int a=0;a<9;a++)for(int b=0;b<9;b++)if(!A[a][b])N[a]=b;
  for(int a=0;a<9;a++)for(int b=0;b<9;b++)S[a][b]=A[a][N[b]];
  for(int d=0;d<9;d++){dirs[d][0]=1;dirs[d][1]=d;}
  dirs[9][0]=0;dirs[9][1]=1;
  for(int d=0;d<10;d++)for(int x=0;x<9;x++)for(int y=0;y<9;y++){
    int c=dot(d,x,y),k=x*9+y;
    if(k<64)line[d][c].lo|=1ULL<<k;else line[d][c].hi|=1ULL<<(k-64);
  }
  FILE*f=fopen(argv[1],"r");if(!f)return 3;
  int cases;if(fscanf(f,"%d",&cases)!=1)return 4;
  for(int z=0;z<cases;z++){
    if(fscanf(f,"%99s%d%d",name,&m,&dim)!=3)return 5;
    if(m>32||dim>64)return 6;
    for(int j=0;j<m;j++)for(int c=0;c<2;c++)if(fscanf(f,"%d",&p[j][c])!=1)return 7;
    for(int j=0;j<dim;j++)for(int k=0;k<2*m;k++)if(fscanf(f,"%d",&base[j][k])!=1)return 8;
    prepare();tested=found=0;memset(failed,0,sizeof(failed));memset(b,0,sizeof(b));test();
    for(int pivot=0;pivot<dim;pivot++){
      memcpy(b,base[pivot],sizeof(b));enumerate(pivot+1);
    }
    printf("RESULT %s dim=%d projective_assignments=%llu coverings=%llu\n",name,dim,tested,found);fflush(stdout);
    printf("REJECTION_FIBRES %s:",name);
    for(int k=0;k<81;k++)if(failed[k])printf(" (%d,%d):%llu",k/9,k%9,failed[k]);
    puts("");fflush(stdout);
  }
  fclose(f);return 0;
}
