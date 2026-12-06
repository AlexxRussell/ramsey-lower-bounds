// Independent exact check of a 2-colouring given as a 0/1 matrix (1 = red, 0 = blue, diagonal ignored).
//   rcheck FILE K L [shard nshards]
// Reports whether the red graph has a K_K and whether the blue graph has a K_L.
// Method: plain ordered enumeration of cliques (each clique is generated once, smallest vertex first);
// the only pruning is "current size + candidates left < target".  No symmetry is assumed and no colouring
// bound is used, on purpose: this shares nothing with the search code or with verify_ramsey.py.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <string>
#include <fstream>
#include <iostream>
using namespace std;
static const int W = 6;                      // 384 bits
struct B { uint64_t w[W]; };
static inline int cnt(const B& a){ int c=0; for(int i=0;i<W;i++) c+=__builtin_popcountll(a.w[i]); return c; }
static int n; static vector<B> adjR, adjB;
static long long nodes; static int target; static bool found; static vector<int> wit;
static void rec(const vector<B>& adj, B P, int size, vector<int>& R){
  nodes++;
  if(size>=target){ found=true; wit=R; return; }
  int left=cnt(P);
  for(int i=0;i<W && !found;i++){
    while(P.w[i] && !found){
      if(size+left<target) return;          // even taking every remaining candidate is too few
      int b=__builtin_ctzll(P.w[i]); int v=i*64+b;
      P.w[i]&=P.w[i]-1; left--;
      B Q; for(int j=0;j<W;j++) Q.w[j]=P.w[j]&adj[v].w[j];
      R.push_back(v); rec(adj,Q,size+1,R); R.pop_back();
    }
  }
}
static bool has_clique(const vector<B>& adj,int t,int shard,int nsh){
  target=t; found=false; nodes=0; wit.clear();
  for(int v=0;v<n && !found;v++){
    if(v%nsh!=shard) continue;
    B P; memset(&P,0,sizeof P);
    for(int u=v+1;u<n;u++) if(adj[v].w[u/64]>>(u%64)&1) P.w[u/64]|=1ULL<<(u%64);
    vector<int> R; R.push_back(v); rec(adj,P,1,R);
  }
  return found;
}
int main(int argc,char**argv){
  if(argc<4){ fprintf(stderr,"usage\n"); return 2; }
  int K=atoi(argv[2]), L=atoi(argv[3]); int shard=argc>5?atoi(argv[4]):0, nsh=argc>5?atoi(argv[5]):1;
  ifstream f(argv[1]); string s; f>>n; if(n<=0||n>W*64){ fprintf(stderr,"bad n\n"); return 2; }
  vector<string> rows(n); for(int i=0;i<n;i++){ f>>rows[i]; if((int)rows[i].size()!=n){ fprintf(stderr,"bad row %d\n",i); return 2; } }
  adjR.assign(n,B()); adjB.assign(n,B()); for(int i=0;i<n;i++){ memset(&adjR[i],0,sizeof(B)); memset(&adjB[i],0,sizeof(B)); }
  long long red=0, blue=0; bool circ=true;
  for(int i=0;i<n;i++) for(int j=0;j<n;j++){
    char c=rows[i][j]; if(c!='0'&&c!='1'){ fprintf(stderr,"bad char\n"); return 2; }
    if(rows[j][i]!=c){ printf("NOT SYMMETRIC at %d %d\n",i,j); return 2; }
    if(i==j){ if(c!='0'){ printf("NONZERO DIAGONAL at %d\n",i); return 2; } continue; }
    if(rows[0][((j-i)%n+n)%n]!=c) circ=false;
    if(c=='1'){ adjR[i].w[j/64]|=1ULL<<(j%64); red++; } else { adjB[i].w[j/64]|=1ULL<<(j%64); blue++; }
  }
  printf("n=%d red_edges=%lld blue_edges=%lld circulant=%s shard=%d/%d\n",n,red/2,blue/2,circ?"yes":"no",shard,nsh);
  bool r=has_clique(adjR,K,shard,nsh);
  printf("red K_%d: %s nodes=%lld",K,r?"FOUND":"none",nodes); if(r){ printf(" witness:"); for(int v:wit) printf(" %d",v);} printf("\n"); fflush(stdout);
  bool b=has_clique(adjB,L,shard,nsh);
  printf("blue K_%d: %s nodes=%lld",L,b?"FOUND":"none",nodes); if(b){ printf(" witness:"); for(int v:wit) printf(" %d",v);} printf("\n");
  printf("VERDICT (%d,%d)-colouring of K_%d on this shard: %s\n",K,L,n,(!r&&!b)?"ACCEPT":"REJECT");
  return (!r&&!b)?0:1;
}
