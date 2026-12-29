#include <cstdio>
#include <cstdlib>
#include <vector>
#include <algorithm>
using namespace std; typedef unsigned U;
#define PC __builtin_popcount
#define EACH(x,S) for(U _##x=(S),x;_##x&&(x=__builtin_ctz(_##x),1);_##x&=_##x-1)
struct G{U adj[16];int twin[16];int cod[16][16];}; vector<G> gs; G A;
U H[16],B[16]; long long lev[17],nodes,cap; int need[17][16]; // need[k][i]: # vertices >=k not A-adj to i
static bool rule(int n){ // both B in C^3 and H in C^4 on vertices 0..n-1
  static bool nt[16][16]; int rem=16-n;
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){ bool ab=B[i]>>j&1,aa=A.adj[i]>>j&1,at=A.twin[i]==A.twin[j];
    bool x= ab||aa? false:true; // H-adjacent => not H-twins
    if(H[i]!=H[j]) x=true;
    int ca=A.cod[i][j],cb=PC(B[i]&B[j]);
    if(aa&&!(ca<=1&&cb<=ca+1&&cb+rem>=ca+1)) x=true;
    if(ab&&!(ca>=1&&ca<=2&&cb<=ca-1&&cb+rem>=ca-1)) x=true;
    if(at) x=true;
    nt[i][j]=nt[j][i]=x;
    // B rule: two non-twins have only twin common neighbours
    U c=B[i]&B[j]; if((c&(c-1))){ bool nb=ab||at||B[i]!=B[j]; if(nb) EACH(a,c)EACH(b,c) if(a<b){ if((B[a]!=B[b])||(B[a]>>b&1)||A.twin[a]==A.twin[b]) return false; } }
  }
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(nt[i][j]){U c=H[i]&H[j]; if(!(c&(c-1)))continue;
    EACH(a,c)EACH(b,c)if(a<b&&nt[a][b]){U d=H[a]&H[b]; if(c&d)return false; EACH(x,c) if(d&~H[x])return false;}}
  return true;}
static void rec(int k){ if(nodes>cap)return; nodes++;lev[k]++; if(k==16)return;
  U al=((1u<<k)-1)&~A.adj[k]; for(int j=0;j<k;j++) if(PC(B[j])==4) al&=~(1u<<j);
  U force=0; for(int j=0;j<k;j++) if(4-PC(B[j])>need[k+1][j]) force|=1u<<j; // must take
  if(force&~al) return;
  for(U s=al;;s=(s-1)&al){ if((s&force)==force&&PC(s)<=4&&4-PC(s)<=need[k+1][k]){
      bool ok=true;
      EACH(j,s)B[j]|=1u<<k; B[k]=s; U h=((1u<<k)-1)&~s&~A.adj[k]; EACH(j1,h)H[j1]|=1u<<k; H[k]=h;
      if(ok&&rule(k+1)) rec(k+1);
      EACH(j2,s)B[j2]&=~(1u<<k); EACH(j3,h)H[j3]&=~(1u<<k); B[k]=H[k]=0; }
    if(!s)break; } }
int main(int c,char**v){ FILE*f=fopen("A.txt","r");int n; while(fscanf(f,"%d",&n)==1){vector<int>w(n),a(n);for(int&x:w)fscanf(f,"%d",&x);for(int&x:a)fscanf(f,"%d",&x);
    G g;int id=0;for(int i=0;i<n;i++)for(int t=0;t<w[i];t++)g.twin[id++]=i; for(int i=0;i<16;i++){g.adj[i]=0;for(int j=0;j<16;j++)if(a[g.twin[i]]>>g.twin[j]&1)g.adj[i]|=1u<<j;} gs.push_back(g);}
  int sh=atoi(v[1]),ns=atoi(v[2]); cap=1LL<<60; for(int a=sh;a<25;a+=ns){ G g0=gs[a]; int p[16]; FILE*o=fopen("orders.txt","r"); int id; while(fscanf(o,"%d",&id)==1){int q[16];for(int&x:q)fscanf(o,"%d",&x); if(id==a)copy(q,q+16,p);} fclose(o);
    for(int i=0;i<16;i++){A.adj[i]=0;A.twin[i]=g0.twin[p[i]];for(int j=0;j<16;j++)if(g0.adj[p[i]]>>p[j]&1)A.adj[i]|=1u<<j;}
    for(int i=0;i<16;i++)for(int j=0;j<16;j++)A.cod[i][j]=PC(A.adj[i]&A.adj[j]);
    for(int k=0;k<=16;k++)for(int i=0;i<16;i++)need[k][i]=PC((0xffffu>>k<<k)&~A.adj[i]&~(1u<<i));
    nodes=0;for(auto&x:lev)x=0;for(int i=0;i<16;i++)B[i]=H[i]=0;rec(0);
    printf("%d nodes %lld |",a,nodes);for(auto x:lev)printf(" %lld",x);puts("");fflush(stdout);} }
