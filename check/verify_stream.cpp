// verify_stream: independent checker for the proof stream of the sign-table search. It shares no code with the search program, only the format below.
// Statement checked: let n points be given, the first h of them (counterclockwise) the convex hull, the rest inside, every determinant of a triple >= 1 in
// absolute value, twice the hull area <= HULL, every determinant <= TRI, and sum w_i w_j w_k D^2 <= COV for all probability weights on the hull vertices (if COV is given).
// Then the sign table of the configuration (up to rotation and reflection of the hull labels) is among the printed words.
// Only this file has to be trusted: neither the search program, nor its order, nor its numbers are believed.
//
// Stream: roots  R + (n-h) rows of h bytes (how many rays from vertex i to i+1,i+2,... come before the ray to the point);  node: N | C | O | W | S triple(u16) | X length(u32) records; E at the end.
// Triples are numbered from 1 in lexicographic order. Records of a certificate (y = log2 of a determinant, a row g.y+c<=0 is used with multiplier step>=0):
//  1 src(u32) k(u16) step(u32): src=4*r+p, r the number of the relation (o; a<b<c<d, none equal to o; nested loops o,a,b,c,d), [oab][ocd]-[oac][obd]+[oad][obc]=0; term p stands alone against the other two; weights k and 256-k on terms p+1 and p+2
//  2 a(u16) len(u8) (triple u16, weight u16)*len step(u32): the area a (0 = the whole hull) is the sum of the listed ones
//  3 h weights u16, m(u16), (triple u16, weight u16)*m, step(u32): covariance
// verify_stream tree  N H HULL TRI COV PART PARTS LEVEL [KMAX] < stream > words   HULL and TRI in thousandths, COV in millionths (0: absent)
//   KMAX: the occupancy table is used only for k<KMAX, beyond that the trivial 2k+1 (needed when the table itself is being checked)
// verify_stream words N H HULL TRI COV WORD_FILE      < stream > words
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
typedef int64_t ll; typedef __int128 LL; typedef uint64_t u64; typedef uint32_t u32;
[[noreturn]] static void bad(const string&m){ throw runtime_error(m); }
#define REQ(c,m) do{ if(!(c)) bad(m); }while(0)
static inline void plus64(ll&a,ll b){ if(__builtin_add_overflow(a,b,&a)) bad("overflow"); }
// ---- log2 with directed rounding, unit 2^-40
static const int FP=40; static vector<ll> LO,HI;
static void lg(u64 x,ll&lo,ll&hi){ int e=63-__builtin_clzll(x); const unsigned __int128 one=(unsigned __int128)1<<62; unsigned __int128 a=((unsigned __int128)x<<62)>>e,b=a; ll l=0,h=0; // a: down, b: up (the shift is exact, x<2^32)
  for(int i=FP-1;i>=0;i--){ a=a*a>>62; if(a>=2*one){a>>=1; l|=1ll<<i;} b=(b*b+one-1)>>62; if(b>=2*one){b=(b+1)>>1; h|=1ll<<i;} } lo=((ll)e<<FP)+l; hi=((ll)e<<FP)+h+1; }
static ll rlo(u64 a,u64 b){ ll x,y,u,v; lg(a,x,y); lg(b,u,v); return x-v; } static ll rhi(u64 a,u64 b){ ll x,y,u,v; lg(a,x,y); lg(b,u,v); return y-u; }
static const int MX=16,MD=561;
struct Geo{ int n,h,dim=0; int ref[MX][MX][MX]{}; int tri[MD][3]; struct Pl{int t[3][2];int sg[3];}; vector<array<int,4>> aff; vector<Pl> pl; vector<int> aof[MD],pof[MD];
  Geo(int n,int h):n(n),h(h){ REQ(n>=3&&n<=MX&&h>=3&&h<=n,"size"); for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)for(int k=j+1;k<n;k++){ int t=++dim; tri[t][0]=i;tri[t][1]=j;tri[t][2]=k; ref[i][j][k]=ref[j][k][i]=ref[k][i][j]=t; ref[j][i][k]=ref[i][k][j]=ref[k][j][i]=-t; }
    for(int a=0;a<n;a++)for(int b=a+1;b<n;b++)for(int c=b+1;c<n;c++)for(int d=c+1;d<n;d++){ int r=aff.size(); aff.push_back({ref[b][c][d],-ref[a][c][d],ref[a][b][d],-ref[a][b][c]}); for(int x:aff[r]) aof[abs(x)].push_back(r); }
    for(int o=0;o<n;o++)for(int a=0;a<n;a++)if(a!=o)for(int b=a+1;b<n;b++)if(b!=o)for(int c=b+1;c<n;c++)if(c!=o)for(int d=c+1;d<n;d++)if(d!=o){ int r=pl.size(); Pl p{{{ref[o][a][b],ref[o][c][d]},{ref[o][a][c],ref[o][b][d]},{ref[o][a][d],ref[o][b][c]}},{1,-1,1}}; pl.push_back(p); for(auto&q:p.t) for(int x:q) pof[abs(x)].push_back(r); } } };
struct S{ signed char v[MD]; int g(int r)const{ return r>0?v[r]:-v[-r]; } };
struct In{ vector<unsigned char> b; size_t p=0,e=0; In():b(1<<22){} int c(){ if(p==e){ e=fread(b.data(),1,b.size(),stdin); p=0; if(!e) bad("truncated stream"); } return b[p++]; } u32 u16(){ u32 a=c(); return a|(u32)c()<<8; } u32 u4(){ u32 a=u16(); return a|u16()<<16; } bool eof(){ if(p<e) return false; e=fread(b.data(),1,b.size(),stdin); p=0; return e==0; } void skip(u32 n){ while(n){ if(p==e) {c();p--;} size_t k=min<size_t>(n,e-p); p+=k; n-=k; } } };
struct Checker{ Geo G; In in; ll hiH,hiT,covhi=0; bool cov=false; ll low[MX]; ll ent[257]; ll nodes=0,conf=0,occ=0,cert=0,open=0,upd=0,early=0,frontier=0; int part=0,parts=1,level=0; u64 pre=1469598103934665603ull; vector<string> words;
  Checker(int n,int h,ll hull,ll tri,ll cv,int kmax):G(n,h){ hiH=rhi(hull,1000); hiT=min(hiH,rhi(tri,1000)); if(cv){ cov=true; covhi=rhi(cv,1000000); }
    // occupancy: a triangle with k points inside; k<=7 are checked by runs with a triangular hull (constants.sh). The entries for k>=8 are never decisive for the disk: TRI=19.643 is already below the entry for k=6, so such a word is excluded by monotonicity alone
    const int T[MX]={10,30,74,80,140,174,205,225,235,255,255,255,255,255,255,255}; for(int k=0;k<MX;k++) low[k]=k?(k<kmax?rlo(T[k],10):LO[2*k+1]):0; // k points inside: a triangulation has 2k+1 triangles
    for(int k=0;k<=256;k++){ int j=256-k; ent[k]=(k?k*(ll)(LO[256]-HI[k]):0)+(j?j*(ll)(LO[256]-HI[j]):0); if(k==0||k==256) ent[k]=0; } }
  // closure under the affine and the three-term relations; false = contradiction
  bool close(S&s,vector<int>&st)const{ while(!st.empty()){ int t=st.back(); st.pop_back();
      for(int r:G.aof[t]){ auto&q=G.aff[r]; int z=0,sum=0,w=0; for(int x:q){ int y=s.g(x); if(!y){z++;w=x;} sum+=y; } if(z==0){ if(sum==4||sum==-4) return false; } else if(z==1&&(sum==3||sum==-3)){ int y=sum>0?-1:1; s.v[abs(w)]=w>0?y:-y; st.push_back(abs(w)); } }
      for(int r:G.pof[t]){ auto&q=G.pl[r]; int T[3],z=0,w=0,sum=0; for(int i=0;i<3;i++){ T[i]=q.sg[i]*s.g(q.t[i][0])*s.g(q.t[i][1]); if(!T[i]){z++;w=i;} sum+=T[i]; } if(z==0){ if(sum==3||sum==-3) return false; } else if(z==1&&(sum==2||sum==-2)){ int need=(sum>0?-1:1)*q.sg[w]; int a=q.t[w][0],b=q.t[w][1]; int A=s.g(a),B=s.g(b); if(A&&!B){ int y=need*A; s.v[abs(b)]=b>0?y:-y; st.push_back(abs(b)); } else if(B&&!A){ int y=need*B; s.v[abs(a)]=a>0?y:-y; st.push_back(abs(a)); } } } } return true; }
  int inside(const S&s,int t)const{ int z=s.v[t]; if(!z) return 0; int a=G.tri[t][0],b=G.tri[t][1],c=G.tri[t][2],m=0; for(int i=G.h;i<G.n;i++) if(i!=a&&i!=b&&i!=c) m+=s.g(G.ref[a][b][i])==z&&s.g(G.ref[b][c][i])==z&&s.g(G.ref[c][a][i])==z; return m; }
  ll lowb(const S&s,int t)const{ return low[inside(s,t)]; }
  bool occupancy(const S&s)const{ for(int t=1;t<=G.dim;t++) if(lowb(s,t)>hiT) return true; return false; }
  ll Gd[MD]; int E[MX*MX]{};
  void certificate(const S&s){ cert++; u32 len=in.u4(); memset(Gd,0,sizeof Gd); LL C=0; u32 used=0; const int n=G.n,h=G.h;
    while(used<len){ int k=in.c(); upd++;
      if(k==1){ u32 src=in.u4(); u32 w=in.u16(); ll st=in.u4(); used+=11; u32 r=src>>2,p=src&3; REQ(r<G.pl.size()&&p<3&&w<=256&&st<(1ll<<31),"product record"); auto&q=G.pl[r]; int T[3]; for(int i=0;i<3;i++) T[i]=q.sg[i]*s.g(q.t[i][0])*s.g(q.t[i][1]); int a=(p+1)%3,b=(p+2)%3; REQ(T[p]&&T[a]==-T[p]&&T[b]==-T[p],"signs of the product");
        for(int x:q.t[p]) plus64(Gd[abs(x)],-256*st); for(int x:q.t[a]) plus64(Gd[abs(x)],w*st); for(int x:q.t[b]) plus64(Gd[abs(x)],(256-(ll)w)*st); C+=(LL)st*ent[w]; }
      else if(k==2){ u32 a=in.u16(); int m=in.c(); REQ(m>0&&m<=MX&&a<=(u32)G.dim,"sum record"); u32 t[MX],w[MX]; for(int i=0;i<m;i++){ t[i]=in.u16(); w[i]=in.u16(); REQ(t[i]>=1&&t[i]<=(u32)G.dim&&w[i]<=256+MX,"sum record"); } ll st=in.u4(); used+=8+4*m; REQ(st<(1ll<<31),"step");
        int tch[3*MX+MX+3],c=0; auto edge=[&](int i,int j,int q){ if(i>j){swap(i,j);q=-q;} E[i*MX+j]+=q; tch[c++]=i*MX+j; }; auto tr=[&](u32 x,int q){ int z=s.v[x]; REQ(z,"unknown sign"); q*=z; int*y=G.tri[x]; edge(y[0],y[1],q); edge(y[1],y[2],q); edge(y[2],y[0],q); };
        for(int i=0;i<m;i++) tr(t[i],1); if(a) tr(a,-1); else for(int i=0;i<h;i++) edge(i,(i+1)%h,-1); bool ok=true; for(int i=0;i<c;i++){ if(E[tch[i]]) ok=false; } for(int i=0;i<c;i++) E[tch[i]]=0; REQ(ok,"areas do not add up");
        ll q=0; for(int i=0;i<m;i++) q+=w[i]; REQ(q>0&&q<60000,"weights"); LL e=0; for(int i=0;i<m;i++) if(w[i]){ e+=(LL)w[i]*(LO[q]-HI[w[i]]); plus64(Gd[t[i]],st*w[i]); } if(e<0) e=0; if(a) plus64(Gd[a],-st*q); else e-=(LL)q*hiH; C+=e*st; }
      else if(k==3){ REQ(cov,"covariance not allowed"); u32 w[MX]; ll W=0; for(int i=0;i<h;i++){ w[i]=in.u16(); REQ(w[i]>0,"weight"); W+=w[i]; } int m=in.u16(); used+=1+2*h+2+4*m+4; REQ(W<60000&&m>0,"covariance"); LL e=0; ll P=0; u32 prev=0; for(int i=0;i<m;i++){ u32 t=in.u16(),q=in.u16(); REQ(t>prev&&t<=(u32)G.dim&&q>0,"covariance"); prev=t; int*y=G.tri[t]; REQ(y[2]<h,"covariance"); e+=(LL)q*(LO[w[y[0]]]+LO[w[y[1]]]+LO[w[y[2]]]-3*HI[W]-HI[q]); P+=q; gt[i]=t; gq[i]=q; } REQ(P<60000,"covariance"); e+=(LL)P*(LO[P]-covhi); ll st=in.u4(); REQ(st<(1ll<<31),"step"); for(int i=0;i<m;i++) plus64(Gd[gt[i]],2*st*gq[i]); C+=e*st; }
      else bad("unknown record"); }
    REQ(used==len,"certificate length"); LL v=C; for(int t=1;t<=G.dim;t++) if(Gd[t]) v+=(LL)Gd[t]*(Gd[t]>0?lowb(s,t):hiT); REQ(v>0,"certificate gives no contradiction"); (void)n; }
  int gt[MD],gq[MD];
  void mix(u64 x){ pre=(pre^x)*1099511628211ull; }
  bool mine(int depth){ if(depth!=level) return true; ll f=frontier++; return f%parts==part; }
  void skip(int depth){ if(!mine(depth)){ REQ(in.c()=='N',"a node of another part was expected"); return; } int op=in.c(); if(depth<level) mix(op); if(op=='S'){ int j=in.u16(); if(depth<level) mix(j); skip(depth+1); skip(depth+1); return; } if(op=='X'){ in.skip(in.u4()); return; } REQ(op=='C'||op=='O'||op=='W',"unknown node"); }
  string word(const S&s)const{ string w; for(int t=1;t<=G.dim;t++){ REQ(s.v[t],"unknown sign in a word"); w+=s.v[t]>0?'+':'-'; } return w; }
  void node(S s,vector<int> st,int depth){ if(!mine(depth)){ REQ(in.c()=='N',"a node of another part was expected"); return; } nodes++; bool ok=close(s,st);
    if(!ok){ // we already have a contradiction; whatever the search did below is not needed
      int op=in.c(); if(depth<level) mix(op); if(op!='C') early++; conf++; if(op=='S'){ int j=in.u16(); if(depth<level) mix(j); skip(depth+1); skip(depth+1); } else if(op=='X') in.skip(in.u4()); else REQ(op=='C'||op=='O'||op=='W',"unknown node"); return; }
    int op=in.c(); if(depth<level) mix(op);
    if(op=='S'){ int j=in.u16(); if(depth<level) mix(j); REQ(j>=1&&j<=G.dim&&!s.v[j],"split on a known triple"); for(int v:{1,-1}){ S q=s; q.v[j]=v; node(q,{j},depth+1); } return; }
    if(op=='X'){ certificate(s); return; } if(op=='O'){ REQ(occupancy(s),"occupancy does not exclude"); occ++; return; } if(op=='W'){ open++; if(depth>=level||part==0) words.push_back(word(s)); return; } bad(op=='C'?"claimed contradiction is absent":"unknown node"); }
  // ---- roots
  vector<vector<int>> prof; void allprof(vector<int>&p){ int i=p.size(),h=G.h; if(i==h){ prof.push_back(p); return; } for(int x=1;x<=h-2;x++){ bool ok=true; for(int a=0;a<i&&ok;a++) ok=(p[a]>=i-a)!=(x>=h+a-i); if(ok){ p.push_back(x); allprof(p); p.pop_back(); } } }
  void tree(){ int h=G.h,m=G.n-h; vector<int> p; allprof(p); map<vector<int>,int> ix; for(auto&q:prof) ix.emplace(q,(int)ix.size()); prof.clear(); for(auto&q:ix){ q.second=(int)prof.size(); prof.push_back(q.first); } int K=prof.size(); LL total=1; for(int i=1;i<=m;i++) total=total*(K+i-1)/i;
    vector<vector<int>> act(2*h,vector<int>(K)); for(int g=0;g<2*h;g++)for(int k=0;k<K;k++){ vector<int> q(h); for(int i=0;i<h;i++) q[i]=g<h?prof[k][(g+i)%h]:h-1-prof[k][((g-i)%h+h)%h]; auto it=ix.find(q); REQ(it!=ix.end(),"symmetry"); act[g][k]=it->second; }
    set<vector<int>> seen; LL cover=0; int roots=0;
    for(;;){ int op=in.c(); if(op=='E') break; REQ(op=='R',"a root was expected"); roots++; vector<int> id(m); for(int j=0;j<m;j++){ vector<int> q(h); for(int i=0;i<h;i++){ q[i]=in.c(); mix(q[i]); } auto it=ix.find(q); REQ(it!=ix.end(),"unknown point type"); id[j]=it->second; }
      set<vector<int>> orb; for(auto&a:act){ vector<int> q(m); for(int j=0;j<m;j++) q[j]=a[id[j]]; sort(q.begin(),q.end()); orb.insert(q); } if(seen.insert(*orb.begin()).second) cover+=orb.size();
      S s; memset(&s,0,sizeof s); vector<int> st; auto put=[&](int r,int v){ int t=abs(r); if(r<0) v=-v; REQ(!s.v[t]||s.v[t]==v,"root"); if(!s.v[t]){ s.v[t]=v; st.push_back(t); } };
      for(int i=0;i<h;i++)for(int j=i+1;j<h;j++)for(int k=j+1;k<h;k++) put(G.ref[i][j][k],1);
      for(int j=0;j<m;j++)for(int i=0;i<h;i++)for(int a=1;a<h;a++) put(G.ref[i][(i+a)%h][h+j],a<=prof[id[j]][i]?1:-1);
      for(int j=0;j<m;j++)for(int k=j+1;k<m;k++){ for(int i=0;i<h;i++){ int x=prof[id[j]][i],y=prof[id[k]][i]; if(x!=y) put(G.ref[i][h+j][h+k],x<y?1:-1); } if(id[j]==id[k]) put(G.ref[0][h+j][h+k],1); } // points of the same type are numbered along the rays from vertex 0
      node(s,st,0); }
    REQ(in.eof(),"trailing data"); REQ(cover==total,"the roots do not cover all cases"); fprintf(stderr,"tree %d %d roots %d frontier %lld prefix %016llx part %d/%d level %d nodes %lld conf %lld occ %lld cert %lld open %lld early %lld upd %lld\n",G.n,h,roots,(long long)frontier,(unsigned long long)pre,part,parts,level,(long long)nodes,(long long)conf,(long long)occ,(long long)cert,(long long)open,(long long)early,(long long)upd); }
  void wordsMode(const char*file){ ifstream f(file); string w; REQ((bool)f,"no word file"); ll k=0; while(f>>w){ k++; REQ((int)w.size()==G.dim,"word length"); S s; memset(&s,0,sizeof s); for(int t=1;t<=G.dim;t++){ REQ(w[t-1]=='+'||w[t-1]=='-',"word"); s.v[t]=w[t-1]=='+'?1:-1; }
      bool hull=true; for(int i=0;i<G.h&&hull;i++)for(int j=0;j<G.n;j++) if(j!=i&&j!=(i+1)%G.h&&s.g(G.ref[i][(i+1)%G.h][j])!=1){hull=false;break;} REQ(hull,"the first h points are not the hull"); bool ok=true; for(auto&q:G.aff){ int x=0; for(int r:q) x+=s.g(r); if(x==4||x==-4){ok=false;break;} } if(ok) for(auto&q:G.pl){ int x=0; for(int i=0;i<3;i++) x+=q.sg[i]*s.g(q.t[i][0])*s.g(q.t[i][1]); if(x==3||x==-3){ok=false;break;} }
      nodes++; int op=in.c(); if(!ok){ conf++; if(op=='X') in.skip(in.u4()); else REQ(op=='C'||op=='O'||op=='W',"unknown node"); continue; } if(op=='X') certificate(s); else if(op=='O'){ REQ(occupancy(s),"occupancy does not exclude"); occ++; } else if(op=='W'){ open++; words.push_back(w); } else bad("claimed contradiction is absent"); }
    REQ(in.c()=='E'&&in.eof(),"trailing data"); fprintf(stderr,"words %d %d words %lld conf %lld occ %lld cert %lld open %lld upd %lld\n",G.n,G.h,(long long)k,(long long)conf,(long long)occ,(long long)cert,(long long)open,(long long)upd); } };
int main(int c,char**v){ try{ REQ(c>=8,"arguments"); LO.assign(70000,0); HI.assign(70000,0); for(int i=1;i<70000;i++) lg(i,LO[i],HI[i]); for(int i=0;(1<<i)<70000;i++) HI[1<<i]=LO[1<<i]; string m=v[1]; static Checker K(atoi(v[2]),atoi(v[3]),atoll(v[4]),atoll(v[5]),atoll(v[6]),m=="tree"&&c==11?atoi(v[10]):MX);
    if(m=="tree"){ REQ(c==10||c==11,"arguments"); K.part=atoi(v[7]); K.parts=atoi(v[8]); K.level=atoi(v[9]); REQ(K.parts>=1&&K.part>=0&&K.part<K.parts,"part"); K.tree(); } else { REQ(m=="words","mode"); K.wordsMode(v[7]); }
    for(auto&w:K.words) printf("%s\n",w.c_str()); return fflush(stdout)?3:0; } catch(exception&e){ fprintf(stderr,"REJECTED: %s\n",e.what()); return 1; } }
