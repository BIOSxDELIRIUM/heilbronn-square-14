// glue_again: a second, separately written gluing program. Input: a list L of words for n-1 points ("h word"; hull 0..h-1 counterclockwise, least form over rotations and reflections).
// Output: all consistent words X for n points such that EVERY deletion of a hull vertex (in least form) lies in L.
// Completeness: let A->B->Q be consecutive on the hull of X. U=X-A and V=X-B lie in L and share C=X-A-B; the order of the rays from Q labels C in the same way in U and in V;
// triples containing both A and B are positive (AB is a hull edge). So X is recovered from the pair (U with label B, V with labels A and Q).
// Input words may be in any labelling (hull first, counterclockwise): they are first brought to least form, repetitions are dropped.
// No code shared with the search program's own gluing. glue_again N THREADS < list > list;   glue_again N THREADS vid < list for N points > the same list in least form
#include <algorithm>
#include <atomic>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <mutex>
#include <string>
#include <thread>
#include <unordered_set>
#include <vector>
using namespace std; typedef uint64_t u64; typedef uint32_t u32;
static const int M=16;
struct D3{ signed char v[M][M][M]; void set(int i,int j,int k,int s){ v[i][j][k]=v[j][k][i]=v[k][i][j]=s; v[j][i][k]=v[i][k][j]=v[k][j][i]=-s; } };
static void load(D3&d,int n,const string&w){ memset(&d,0,sizeof d); int t=0; for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)for(int k=j+1;k<n;k++) d.set(i,j,k,w[t++]=='+'?1:-1); }
static inline u64 mixh(u64 h,u64 x){ h^=x; h*=0xff51afd7ed558ccdull; h^=h>>32; h*=0xc4ceb9fe1a85ec53ull; return h^(h>>29); }
// least form: start at any hull vertex, either direction, inner points along the rays from the first vertex; '+' before '-'
static string canon(const D3&d,int n,const vector<int>&H){ int h=H.size(); vector<char> on(n,0); for(int x:H) on[x]=1; vector<int> in; for(int i=0;i<n;i++) if(!on[i]) in.push_back(i); string best; for(int a=0;a<h;a++)for(int s:{1,-1}){ vector<int> o(n); for(int j=0;j<h;j++) o[j]=H[((a+s*j)%h+h)%h]; int m=h; for(int x:in){ int k=m; while(k>h&&s*d.v[o[0]][x][o[k-1]]>0){ o[k]=o[k-1]; k--; } o[k]=x; m++; }
    string w; w.reserve(n*(n-1)*(n-2)/6); bool less=best.empty(),more=false; size_t t=0; for(int i=0;i<n&&!more;i++)for(int j=i+1;j<n&&!more;j++)for(int k=j+1;k<n;k++){ char c=s*d.v[o[i]][o[j]][o[k]]>0?'+':'-'; if(!less){ if(c<best[t]) less=true; else if(c>best[t]){ more=true; break; } } w+=c; t++; } if(!more&&less) best=w; } return best; }
static bool hull(const D3&d,int n,const vector<int>&P,vector<int>&H){ H.clear(); int nx[M]; int s=-1,c=0; for(int i:P){ nx[i]=-1; for(int j:P) if(j!=i){ bool ok=true; for(int k:P) if(k!=i&&k!=j&&d.v[i][j][k]<0){ok=false;break;} if(ok){ if(nx[i]>=0) return false; nx[i]=j; } } if(nx[i]>=0){ s=i; c++; } } if(s<0) return false; int x=s; do{ H.push_back(x); x=nx[x]; if(x<0||H.size()>P.size()) return false; }while(x!=s); return (int)H.size()==c; }
struct Ent{ u64 key; u32 child; unsigned char b; unsigned char pad[3]; bool operator<(const Ent&o)const{ return key<o.key; } };
static int N; static vector<pair<int,string>> L; static unordered_set<string> SetL; static vector<Ent> IX;
// order of the rays from q among the points except skip, side s
static void rays(const D3&d,int n,int q,int skip,int s,int*o,int&m){ m=0; o[m++]=q; for(int x=0;x<n;x++) if(x!=q&&x!=skip){ int k=m; while(k>1&&s*d.v[q][x][o[k-1]]>0){ o[k]=o[k-1]; k--; } o[k]=x; m++; } }
static u64 key(const D3&d,const int*o,int m,int s){ u64 h=0x9e3779b97f4a7c15ull,x=0; int c=0; for(int i=1;i<m;i++)for(int j=i+1;j<m;j++)for(int k=j+1;k<m;k++){ x=x*2+(s*d.v[o[i]][o[j]][o[k]]>0); if(++c==64){ h=mixh(h,x); x=0; c=0; } } return mixh(h,x*131+c); }
int main(int argc,char**argv){ if(argc<3) return 2; N=atoi(argv[1]); int J=atoi(argv[2]); bool vid=argc>3&&string(argv[3])=="vid"; const int c=vid?N:N-1; int h; string w; while(cin>>h>>w){ if((int)w.size()!=c*(c-1)*(c-2)/6||h<3||h>c) return 2; L.emplace_back(h,w); }
  { atomic<size_t> cu{0}; atomic<bool> bd{false}; vector<thread> T; for(int t=0;t<J;t++) T.emplace_back([&]{ D3 d; vector<int> P(c),H; for(int k=0;k<c;k++) P[k]=k; for(size_t i;(i=cu++)<L.size();){ load(d,c,L[i].second); bool ok=hull(d,c,P,H)&&(int)H.size()==L[i].first; for(int x:H) ok&=x<L[i].first; if(!ok){ bd=true; return; } L[i].second=canon(d,c,H); } }); for(auto&x:T) x.join(); if(bd){ fprintf(stderr,"input word: the first h points are not the hull\n"); return 1; } sort(L.begin(),L.end()); L.erase(unique(L.begin(),L.end()),L.end()); for(auto&x:L) SetL.insert(char('a'+x.first)+x.second); }
  if(vid){ for(auto&x:L) printf("%d %s\n",x.first,x.second.c_str()); return 0; }
  size_t K=L.size(); vector<vector<Ent>> loc(J); vector<string> err(J); auto run=[&](auto f){ vector<thread> T; for(int t=0;t<J;t++) T.emplace_back(f,t); for(auto&x:T) x.join(); };
  atomic<size_t> cur{0}; atomic<bool> fail{false};
  run([&](int t){ D3 d; int o[M],m; for(size_t i;(i=cur++)<K;){ load(d,c,L[i].second); int h=L[i].first; vector<int> H; vector<int> P(c); for(int k=0;k<c;k++) P[k]=k; if(!hull(d,c,P,H)||(int)H.size()!=h||canon(d,c,H)!=L[i].second){ fail=true; return; } for(int b=0;b<h;b++){ int q=(b+1)%h; rays(d,c,q,b,1,o,m); loc[t].push_back({key(d,o,m,1),(u32)i,(unsigned char)b,{0,0,0}}); } } });
  if(fail){ fprintf(stderr,"input word not in least form\n"); return 1; } for(auto&v:loc){ IX.insert(IX.end(),v.begin(),v.end()); v.clear(); v.shrink_to_fit(); } sort(IX.begin(),IX.end()); vector<u32> dir((1u<<22)+1,0); for(auto&e:IX) dir[(e.key>>42)+1]++; for(size_t i=1;i<dir.size();i++) dir[i]+=dir[i-1];
  atomic<u64> look{0},pairs{0},cons{0},pass{0}; vector<vector<string>> out(J); cur=0;
  run([&](int t){ D3 d,u,X; int o[M],p[M],m,mu; vector<string>&R=out[t]; size_t lim=1u<<18; u64 l=0,pr=0,cs=0,ps=0; vector<int> H,all(N); for(int i=0;i<N;i++) all[i]=i; for(size_t i;(i=cur++)<K;){ load(d,c,L[i].second); int h=L[i].first; for(int s:{1,-1})for(int a=0;a<h;a++)for(int q=0;q<h;q++) if(q!=a){ rays(d,c,q,a,s,o,m); u64 k=key(d,o,m,s); l++; u32 z=k>>42; auto it=lower_bound(IX.begin()+dir[z],IX.begin()+dir[z+1],Ent{k,0,0,{0,0,0}}); for(;it!=IX.end()&&it->key==k;++it){ pr++;
            load(u,c,L[it->child].second); int hu=L[it->child].first; rays(u,c,(it->b+1)%hu,it->b,1,p,mu); // labels 0..m-1 are C, m is A, m+1 is B
            bool ok=true; signed char A[M][M],B[M][M]; for(int x=0;x<m;x++)for(int y=0;y<m;y++) if(x!=y){ A[x][y]=s*d.v[a][o[x]][o[y]]; B[x][y]=u.v[it->b][p[x]][p[y]]; }
            // [cAB][cde]-[cAd][cBe]+[cAe][cBd]=0 with [cAB]>0
            for(int x=0;x<m&&ok;x++)for(int y=0;y<m&&ok;y++) if(y!=x)for(int e=y+1;e<m;e++) if(e!=x){ int f=s*d.v[o[x]][o[y]][o[e]]; int g=-(A[y][x]*B[e][x]),r=A[e][x]*B[y][x]; if(f==g&&g==r){ok=false;break;} } // [cAd]=[Adc]=A[d][c]
            if(!ok) continue; cs++; memset(&X,0,sizeof X); for(int x=0;x<m;x++)for(int y=x+1;y<m;y++){ for(int e=y+1;e<m;e++) X.set(x,y,e,s*d.v[o[x]][o[y]][o[e]]); X.set(m,x,y,A[x][y]); X.set(m+1,x,y,B[x][y]); } for(int x=0;x<m;x++) X.set(m,m+1,x,1);
            if(!hull(X,N,all,H)) continue; bool good=true; for(size_t v=0;v<H.size()&&good;v++){ vector<int> P,G; for(int x=0;x<N;x++) if(x!=H[v]) P.push_back(x); if(!hull(X,N,P,G)){ good=false; break; } D3 Y; memset(&Y,0,sizeof Y); int re[M]; for(int x=0;x<c;x++) re[P[x]]=x; for(int x=0;x<c;x++)for(int y=x+1;y<c;y++)for(int e=y+1;e<c;e++) Y.set(x,y,e,X.v[P[x]][P[y]][P[e]]); for(int&x:G) x=re[x]; good=SetL.count(char('a'+G.size())+canon(Y,c,G))>0; }
            if(good){ ps++; R.push_back((H.size()<10?"0":"")+to_string(H.size())+" "+canon(X,N,H)); if(R.size()>lim){ sort(R.begin(),R.end()); R.erase(unique(R.begin(),R.end()),R.end()); lim=max(lim,2*R.size()); } } } } }
    look+=l; pairs+=pr; cons+=cs; pass+=ps; });
  vector<string> Z; for(auto&v:out){ Z.insert(Z.end(),v.begin(),v.end()); v.clear(); } sort(Z.begin(),Z.end()); Z.erase(unique(Z.begin(),Z.end()),Z.end()); for(auto&s:Z) printf("%s\n",s.c_str()+(s[0]=='0')); fprintf(stderr,"n=%d children %zu labels %zu lookups %llu pairs %llu consistent %llu passed %llu distinct %zu\n",N,K,IX.size(),(unsigned long long)look,(unsigned long long)pairs,(unsigned long long)cons,(unsigned long long)pass,Z.size()); return 0; }
