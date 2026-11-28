// Exact search for covers of M_n(F_2) with at most four centres, n<=4.
// Build: c++ -O3 -std=c++17 binary_search.cpp -o binary_search ;  run: ./binary_search n [certificate.json]   (n = 2, 3, 4)
// Row-major bits, addition = xor. No external packages.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <numeric>
#include <vector>
using namespace std;
struct Op { int type,i,j; }; // 0 row add, 1 col add, 2 row swap, 3 col swap, 4 conjugate add, 5 conjugate swap
int n;
int rowadd(int x,int i,int j){return x^(((x>>(n*j))&((1<<n)-1))<<(n*i));}
int coladd(int x,int i,int j){ // column i += column j
    for(int k=0;k<n;k++) if(x&(1<<(n*k+j)))x^=1<<(n*k+i);
    return x;
}
int rowswap(int x,int i,int j){int a=((x>>(n*i))^(x>>(n*j)))&((1<<n)-1);return x^(a<<(n*i))^(a<<(n*j));}
int colswap(int x,int i,int j){for(int k=0;k<n;k++)if(((x>>(n*k+i))^(x>>(n*k+j)))&1)x^=(1<<(n*k+i))|(1<<(n*k+j));return x;}
int act(int x,Op g){switch(g.type){case 0:return rowadd(x,g.i,g.j);case 1:return coladd(x,g.i,g.j);case 2:return rowswap(x,g.i,g.j);case 3:return colswap(x,g.i,g.j);case 4:return coladd(rowadd(x,g.i,g.j),g.j,g.i);default:return colswap(rowswap(x,g.i,g.j),g.i,g.j);}}
int rankof(int x){int a[4],r=0;for(int i=0;i<n;i++)a[i]=(x>>(n*i))&((1<<n)-1);for(int j=0;j<n;j++){int k=r;while(k<n&&!(a[k]&(1<<j)))k++;if(k==n)continue;swap(a[r],a[k]);for(int i=r+1;i<n;i++)if(a[i]&(1<<j))a[i]^=a[r];r++;}return r;}
int main(int argc,char**argv){
    n=argc>1?atoi(argv[1]):4;assert(n>=2&&n<=4);int N=1<<(n*n);
    vector<uint8_t> rk(N);vector<int> gl;
    for(int x=0;x<N;x++){rk[x]=rankof(x);if(rk[x]==n)gl.push_back(x);}
    cout<<"n="<<n<<" matrices="<<N<<" GL="<<gl.size()<<endl;
    ofstream cert;
    bool firstcert=true;
    if(argc>2){cert.open(argv[2]);cert<<"{\"n\":"<<n<<",\"records\":[\n";}
    // Positive control, five centres when n=4.
    vector<int> canonical{0};for(int i=0;i<n;i++)canonical.push_back(1<<i);
    for(int x=0;x<N;x++){bool hit=false;for(int d:canonical)hit|=rk[x^d]<n;assert(hit);}
    long totalorbits=0;
    for(int r=1;r<=n;r++){
        int B=0;for(int i=0;i<r;i++)B|=1<<(n*i+i);
        vector<Op> gens;
        for(int i=0;i<r;i++)for(int j=0;j<r;j++)if(i!=j)gens.push_back({4,i,j});
        for(int i=0;i<r;i++)for(int j=i+1;j<r;j++)gens.push_back({5,i,j});
        for(int i=r;i<n;i++)for(int j=r;j<n;j++)if(i!=j){gens.push_back({0,i,j});gens.push_back({1,i,j});}
        for(int i=r;i<n;i++)for(int j=i+1;j<n;j++){gens.push_back({2,i,j});gens.push_back({3,i,j});}
        for(int i=0;i<r;i++)for(int j=r;j<n;j++){gens.push_back({0,i,j});gens.push_back({1,i,j});}
        for(auto g:gens){assert(act(0,g)==0);assert(act(B,g)==B);}
        vector<int> allowed;vector<uint8_t> admissible(N),seen(N);
        for(int x=0;x<N;x++)if(rk[x]<=r&&rk[x^B]<=r){allowed.push_back(x);admissible[x]=1;}
        vector<int> base;for(int x:gl)if(rk[x^B]==n)base.push_back(x);
        int orbits=0,maxsurvivors=0;
        for(int C:allowed){if(seen[C])continue;orbits++;
            vector<int> orbit{C};seen[C]=1;
            for(size_t k=0;k<orbit.size();k++)for(auto g:gens){int y=act(orbit[k],g);assert(admissible[y]);if(!seen[y]){seen[y]=1;orbit.push_back(y);}}
            vector<int> candidates;for(int d:allowed)if(rk[d^C]<=r)candidates.push_back(d);
            vector<int> witnesses;
            for(int x:base)if(rk[x^C]==n){witnesses.push_back(x);candidates.erase(remove_if(candidates.begin(),candidates.end(),[&](int d){return rk[x^d]==n;}),candidates.end());if(candidates.empty())break;}
            maxsurvivors=max(maxsurvivors,(int)candidates.size());
            if(!candidates.empty()){
                int d=candidates[0];int miss=0;for(int x=0;x<N;x++)if(rk[x]==n&&rk[x^B]==n&&rk[x^C]==n&&rk[x^d]==n)miss++;
                assert(miss==0);cout<<"FOUND cover 0 "<<B<<" "<<C<<" "<<d<<" r="<<r<<endl;return 0;
            }
            if(cert.is_open()){
                if(!firstcert)cert<<",\n";firstcert=false;
                cert<<"{\"r\":"<<r<<",\"C\":"<<C<<",\"orbit_size\":"<<orbit.size()<<",\"witnesses\":[";
                for(size_t j=0;j<witnesses.size();j++){if(j)cert<<",";cert<<witnesses[j];}cert<<"]}";
            }
        }
        totalorbits+=orbits;cout<<"r="<<r<<" admissible_C="<<allowed.size()<<" C_orbits="<<orbits<<" covers_at_most_4=0"<<endl;
    }
    cout<<"NO COVER WITH AT MOST FOUR CENTRES; checked_C_orbits="<<totalorbits<<endl;
    if(cert.is_open())cert<<"\n]}\n";
}
