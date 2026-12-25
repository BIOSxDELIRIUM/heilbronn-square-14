// verify_placements: independent checker of the last stage for the square. It shares no code with the search program, only the format below.
// Statement checked: n points whose triples have the signs of the word (the first h are the hull, counterclockwise) cannot lie in the unit square with all
// |determinants| >= W/S^2, except inside one of the windows (allowed only for the word of the known arrangement; windows.py builds them).
// Normalisation: take an enclosing parallelogram of least area and map it to [0,1]^2, determinants can only grow. Of each pair of parallel sides one contains
// a hull edge, and the opposite side touches a vertex that projects between the ends of that edge (NOTE, section 4). After a rotation of the square:
// edge a,b=a+1 on x=0, edge c,d=c+1 on y=0, vertex r on x=1, vertex s on y=1, in the cyclic order a,b<=c,d<=r<=s<=a. All such placements are generated here.
// Coordinates are multiplied by S=2^20; a point has three coordinates x, y, z=2S-x-y, each with integer bounds rounded outwards.
// Stream: word W; placement p a c r s; a node = records and an end:
//  D k u v low       coordinate k of point u is not less than that of v (hull chains, projections); low=1 moves the lower bound of u, 0 the upper bound of v
//  P J u' u who f val   (length of flush edge J)*(gap u'-u across) >= sum of two determinants; f = axis | low<<2; new bound val
//  T abc who f vals  determinant (a,b,c) >= its threshold on the box; f = axis | low<<2 | high<<3
//  r who             recompute the bounds of a point through x+y+z=2S;   E empty
//  V var sign val n (abc,k)*n   bound of a variable by a combination of tangent inequalities;  v apply all V at once and recompute all points
//  S who k m         split of a coordinate;  X abc | Y J u' u | K n (abc,k)*n | N i | E   ends: triple, product, combination, window, empty
// verify_placements H W WORDS WORD_OF_THE_ARRANGEMENT WINDOWS < stream
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std; typedef int64_t ll; typedef __int128 LL; typedef uint64_t u64;
#define REQ(c,m) do{ if(!(c)) throw runtime_error(m); }while(0)
static const int N=14,S=1<<20,T=2*S; static inline ll ab(ll x){ return x<0?-x:x; }
struct In{ vector<unsigned char> b; size_t p=0,e=0; In():b(1<<22){} int c(){ if(p==e){ e=fread(b.data(),1,b.size(),stdin); p=0; REQ(e,"truncated stream"); } return b[p++]; } int u16(){ int a=c(); return a|c()<<8; } int i32(){ uint32_t x=0; for(int i=0;i<4;i++) x|=(uint32_t)c()<<(8*i); return (int)x; } u64 q(){ u64 x=0; for(int i=0;i<8;i++) x|=(u64)c()<<(8*i); return x; } bool eof(){ if(p<e) return false; e=fread(b.data(),1,b.size(),stdin); p=0; return e==0; } } in;
struct V3{ int v[3]; }; struct Reg{ int lo[3],hi[3]; };
static bool norm(Reg&r){ if((ll)r.lo[0]+r.lo[1]+r.lo[2]>T||(ll)r.hi[0]+r.hi[1]+r.hi[2]<T) return false; for(int j=0;j<3;j++){ int a=(j+1)%3,b=(j+2)%3; r.lo[j]=max(r.lo[j],T-r.hi[a]-r.hi[b]); r.hi[j]=min(r.hi[j],T-r.lo[a]-r.lo[b]); if(r.hi[j]<r.lo[j]) return false; } return true; }
// vertices of the polygon {lo<=x,y,z<=hi, x+y+z=T}: two bounds are active
static int verts(const Reg&r,V3*o){ int m=0; for(int j=0;j<3;j++){ int a=(j+1)%3,b=(j+2)%3; for(int x:{r.lo[a],r.hi[a]})for(int y:{r.lo[b],r.hi[b]}){ int z=T-x-y; if(z<r.lo[j]||z>r.hi[j]) continue; V3 q; q.v[a]=x; q.v[b]=y; q.v[j]=z; bool dup=false; for(int i=0;i<m&&!dup;i++) dup=o[i].v[0]==q.v[0]&&o[i].v[1]==q.v[1]; if(!dup) o[m++]=q; } } return m; }
static inline ll D(const V3&a,const V3&b,const V3&c){ return (ll)(b.v[0]-a.v[0])*(c.v[1]-a.v[1])-(ll)(b.v[1]-a.v[1])*(c.v[0]-a.v[0]); }
struct Word{ int s[N][N][N]{}; ll w[N][N][N]{}; int h; string t;
  Word(int h,const string&x,ll W):h(h),t(x){ REQ(x.size()==N*(N-1)*(N-2)/6,"word length"); int p=0; for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)for(int k=j+1;k<N;k++){ char q=x[p++]; REQ(q=='+'||q=='-',"word"); int z=q=='+'?1:-1; s[i][j][k]=s[j][k][i]=s[k][i][j]=z; s[j][i][k]=s[i][k][j]=s[k][j][i]=-z; }
    for(int i=0;i<h;i++)for(int k=0;k<N;k++) if(k!=i&&k!=(i+1)%h) REQ(s[i][(i+1)%h][k]==1,"the first h points are not the hull");
    static const int low[7]={10,30,74,80,140,174,205}; // least area of a triangle with k points inside, in tenths; proved by constants.sh
    for(int i=0;i<N;i++)for(int j=0;j<N;j++)for(int k=0;k<N;k++) if(s[i][j][k]>0){ int c=0; for(int q=h;q<N;q++) c+=q!=i&&q!=j&&q!=k&&s[i][j][q]>0&&s[j][k][q]>0&&s[k][i][q]>0; REQ(c<7,"a triangle with seven points inside does not fit, the word should have gone earlier"); w[i][j][k]=W*low[c]/10; } } };
struct St{ Reg r[N]; };
struct Ctx{ const Word&w; int a,b,c,d,r,s; bool ge[2][N][N]; const vector<array<array<int,4>,N>>*win; };
static ll nodes=0,places=0,leafX=0,leafY=0,leafK=0,leafN=0,leafE=0,ops=0; static int deep=0;
static void trip(const Ctx&C,int src,int&a,int&b,int&c){ a=src&15; b=src>>4&15; c=src>>8&15; REQ(src<4096&&a<N&&b<N&&c<N&&C.w.s[a][b][c]>0,"triple not positive"); }
static ll maxdet(const V3*A,int m,const V3*B,int n,const V3*C,int k){ ll q=INT64_MIN; for(int i=0;i<m;i++)for(int j=0;j<n;j++)for(int l=0;l<k;l++) q=max(q,D(A[i],B[j],C[l])); return q; }
// tangent inequalities at the centre of the box: g.v >= b; v the displacement, |v|<=R; a point with a fixed sum has one variable
struct Lin{ int cx[N],cy[N]; int l[2*N],u[2*N],R[2*N]; bool fix[N];
  Lin(const St&s){ for(int i=0;i<N;i++){ const Reg&q=s.r[i]; cx[i]=(q.lo[0]+q.hi[0])/2; cy[i]=(q.lo[1]+q.hi[1])/2; fix[i]=q.lo[2]==q.hi[2]; if(fix[i]) cy[i]=T-q.lo[2]-cx[i]; l[2*i]=q.lo[0]-cx[i]; u[2*i]=q.hi[0]-cx[i]; l[2*i+1]=q.lo[1]-cy[i]; u[2*i+1]=q.hi[1]-cy[i]; for(int j:{2*i,2*i+1}) R[j]=max(abs(l[j]),abs(u[j])); } }
  // add k*(g.v-b): G += k g, B += k b
  void add(const Ctx&C,int src,LL k,LL*G,LL&B)const{ int a,b,c; trip(C,src,a,b,c); int t[3]={a,b,c}; ll d0=(ll)(cx[b]-cx[a])*(cy[c]-cy[a])-(ll)(cy[b]-cy[a])*(cx[c]-cx[a]); ll e=0; for(int m=0;m<4;m++){ ll X=R[2*a],Y=(m&1?-1:1)*(ll)R[2*b],Z=(m&2?-1:1)*(ll)R[2*c]; e=max(e,ab(Y-Z)*R[2*a+1]+ab(Z-X)*R[2*b+1]+ab(X-Y)*R[2*c+1]); }
    B+=k*(LL)(C.w.w[a][b][c]-d0-e); for(int m=0;m<3;m++){ int i=t[m],j=t[(m+1)%3],q=t[(m+2)%3]; ll gx=cy[j]-cy[q],gy=cx[q]-cx[j]; if(fix[i]) G[2*i]+=k*(LL)(gx-gy); else{ G[2*i]+=k*(LL)gx; G[2*i+1]+=k*(LL)gy; } } }
  LL top(const LL*G)const{ LL q=0; for(int i=0;i<2*N;i++) if(G[i]) q+=G[i]*(G[i]>0?u[i]:l[i]); return q; } };
static void node(const Ctx&C,St s,int depth,bool first){ nodes++; deep=max(deep,depth); vector<array<int,3>> pend; bool dead=false; if(first){ for(int i=0;i<N&&!dead;i++) dead=!norm(s.r[i]); }
  for(;;){ int op=in.c(); if(op=='E'){ REQ(dead,"region not empty"); leafE++; return; } REQ(!dead,"record after an empty region"); ops++;
    if(op=='D'){ int k=in.c(),u=in.c(),v=in.c(),low=in.c(); REQ(k<2&&u<N&&v<N&&C.ge[k][u][v],"no such order"); if(low) s.r[u].lo[k]=max(s.r[u].lo[k],s.r[v].lo[k]); else s.r[v].hi[k]=min(s.r[v].hi[k],s.r[u].hi[k]); }
    else if(op=='r'){ int i=in.c(); REQ(i<N,"point"); dead=!norm(s.r[i]); }
    else if(op=='P'||op=='Y'){ int J=in.c(),v=in.c(),u=in.c(); REQ(J<2&&u<N&&v<N,"product"); int e1=J?C.c:C.a,e2=J?C.d:C.b,g=J?2:1; ll w; if(u==e1){ REQ(v!=e1&&v!=e2,"product"); w=C.w.w[e1][e2][v]; } else { REQ(C.w.s[e1][u][v]>0&&C.w.s[e2][v][u]>0,"signs of the product"); w=C.w.w[e1][u][v]+C.w.w[e2][v][u]; } REQ(w>0,"threshold");
      ll X=(ll)s.r[e1].hi[g]-s.r[e2].lo[g],Y=(ll)s.r[v].hi[J]-s.r[u].lo[J]; if(op=='Y'){ REQ(X<=0||Y<=0||X*Y<w,"product not small"); leafY++; return; } REQ(X>0&&Y>0,"gaps"); int who=in.c(),f=in.c(),val=in.i32(),k=f&3; bool low=f>>2&1;
      if(who==e1&&k==g&&low){ REQ(val<=s.r[e2].lo[g]+w/Y,"bound of the product"); s.r[e1].lo[g]=max(s.r[e1].lo[g],val); } else if(who==e2&&k==g&&!low){ REQ(val>=s.r[e1].hi[g]-w/Y,"bound of the product"); s.r[e2].hi[g]=min(s.r[e2].hi[g],val); } else if(who==v&&k==J&&low){ REQ(val<=s.r[u].lo[J]+w/X,"bound of the product"); s.r[v].lo[J]=max(s.r[v].lo[J],val); } else if(who==u&&k==J&&!low){ REQ(val>=s.r[v].hi[J]-w/X,"bound of the product"); s.r[u].hi[J]=min(s.r[u].hi[J],val); } else REQ(false,"point of the product"); }
    else if(op=='T'){ int a,b,c; trip(C,in.u16(),a,b,c); int who=in.c(),f=in.c(),k=f&3; REQ(k<3&&(who==a||who==b||who==c),"triple record"); ll w=C.w.w[a][b][c]; if(who==b){ int t=a; a=b; b=c; c=t; } else if(who==c){ int t=c; c=b; b=a; a=t; } // a = who, same orientation
      V3 A[12],B[12],Q[12]; int nb=verts(s.r[b],B),nc=verts(s.r[c],Q); REQ(nb&&nc,"empty region");
      for(int side=0;side<2;side++) if(f>>(2+side)&1){ int val=in.i32(); Reg z=s.r[a]; if(side==0){ if(val<=z.lo[k]) continue; z.hi[k]=min(z.hi[k],val); } else { if(val>=z.hi[k]) continue; z.lo[k]=max(z.lo[k],val); } // the part cut off, together with the boundary
          if(norm(z)){ int na=verts(z,A); for(int i=0;i<na;i++){ ll m=maxdet(A+i,1,B,nb,Q,nc); REQ(m<w||(m==w&&A[i].v[k]==val),"triple does not cut"); } } if(side==0) s.r[a].lo[k]=val; else s.r[a].hi[k]=val; } }
    else if(op=='X'){ int a,b,c; trip(C,in.u16(),a,b,c); V3 A[12],B[12],Q[12]; int na=verts(s.r[a],A),nb=verts(s.r[b],B),nc=verts(s.r[c],Q); REQ(na&&nb&&nc&&maxdet(A,na,B,nb,Q,nc)<C.w.w[a][b][c],"triple does not exclude"); leafX++; return; }
    else if(op=='K'){ Lin L(s); int n=in.u16(); LL G[2*N]{},B=0; for(int i=0;i<n;i++){ int src=in.u16(); u64 k=in.q(); REQ(k<(1ull<<55),"multiplier"); L.add(C,src,k,G,B); } REQ(L.top(G)<B,"combination does not exclude"); leafK++; return; }
    else if(op=='V'){ static const LL one=(LL)1<<32; Lin L(s); int var=in.c(),up=in.c(),val=in.i32(),n=in.u16(); REQ(var<2*N&&!(L.fix[var/2]&&var%2),"variable"); LL G[2*N]{},B=0; G[var]=(up?1:-1)*one*S; for(int i=0;i<n;i++){ int src=in.u16(); u64 k=in.q(); REQ(k<(1ull<<55),"multiplier"); L.add(C,src,k,G,B); } int ce=var%2?L.cy[var/2]:L.cx[var/2]; ll x=up?(ll)val-ce:(ll)ce-val; REQ(L.top(G)-B<=(LL)x*one*S,"bound of the combination"); pend.push_back({var,up,val}); }
    else if(op=='v'){ for(auto&q:pend){ Reg&z=s.r[q[0]/2]; int j=q[0]%2; if(q[1]) z.hi[j]=min(z.hi[j],q[2]); else z.lo[j]=max(z.lo[j],q[2]); } pend.clear(); for(int i=0;i<N&&!dead;i++) dead=!norm(s.r[i]); }
    else if(op=='N'){ int i=in.c(); REQ(C.win&&i<(int)C.win->size(),"no such window"); for(int q=0;q<N;q++)for(int j=0;j<2;j++) REQ(s.r[q].lo[j]>=(*C.win)[i][q][2*j]&&s.r[q].hi[j]<=(*C.win)[i][q][2*j+1],"not inside the window"); leafN++; return; }
    else if(op=='S'){ REQ(pend.empty(),"split in the middle of a round"); int i=in.c(),k=in.c(),m=in.i32(); REQ(i<N&&k<3,"split"); St q=s; q.r[i].hi[k]=min(q.r[i].hi[k],m); REQ(norm(q.r[i]),"empty half"); node(C,q,depth+1,false); s.r[i].lo[k]=max(s.r[i].lo[k],m); REQ(norm(s.r[i]),"empty half"); node(C,s,depth+1,false); return; }
    else REQ(false,"unknown record"); } }
int main(int argc,char**argv){ ll W=0,count=0; try{ REQ(argc==6,"arguments"); int h=atoi(argv[1]); W=atoll(argv[2]); REQ(h>=4&&h<=11,"hull"); string rec=argv[4]; vector<array<array<int,4>,N>> win; { ifstream f(argv[5]); int m; REQ((bool)(f>>m)&&m>=0&&m<256,"windows"); win.resize(m); for(auto&x:win)for(auto&y:x)for(int&z:y) REQ((bool)(f>>z),"windows"); }
    ifstream f(argv[3]); string x; REQ((bool)f,"no words"); while(f>>x){ REQ(in.c()=='W',"a word was expected"); count++; static Word*w=nullptr; delete w; w=new Word(h,x,W);
      for(int a=0;a<h;a++)for(int j=1;j<=h-2;j++)for(int u=j+1;u<h;u++)for(int v=max(j+2,u);v<=h;v++){ places++; Ctx C{*w,a,(a+1)%h,(a+j)%h,(a+j+1)%h,(a+u)%h,(a+v)%h,{},x==rec?&win:nullptr}; REQ(in.c()=='p'&&in.c()==C.a&&in.c()==C.c&&in.c()==C.r&&in.c()==C.s,"order of the contacts");
          auto ge=[&](int k,int p,int q){ C.ge[k][p%h][q%h]=true; }; memset(C.ge,0,sizeof C.ge); ge(1,C.a,C.r); ge(1,C.r,C.b); ge(0,C.d,C.s); ge(0,C.s,C.c); // projections
          for(int q=a+1;q<a+u;q++) ge(0,q+1,q); for(int q=a+u;q<a+h;q++) ge(0,q,q+1);          // x increases from b to r and decreases from r to a
          for(int q=a+j+1;q<a+v;q++) ge(1,q+1,q); for(int q=a+v;q<a+j+h;q++) ge(1,q,q+1);      // y increases from d to s and decreases from s to c
          St s; for(auto&z:s.r) z=Reg{{0,0,0},{S,S,T}}; s.r[C.a].hi[0]=s.r[C.b].hi[0]=0; s.r[C.c].hi[1]=s.r[C.d].hi[1]=0; s.r[C.r].lo[0]=S; s.r[C.s].lo[1]=S; node(C,s,0,true); } }
    REQ(in.c()=='Z'&&in.eof(),"trailing data"); } catch(exception&e){ fprintf(stderr,"REJECTED: %s (word %lld, placement %lld, node %lld)\n",e.what(),(long long)count,(long long)places,(long long)nodes); return 1; }
  fprintf(stderr,"placements h=%s threshold %lld words %lld placements %lld nodes %lld triple %lld product %lld combination %lld window %lld empty %lld depth %d records %lld\n",argv[1],(long long)W,(long long)count,(long long)places,(long long)nodes,(long long)leafX,(long long)leafY,(long long)leafK,(long long)leafN,(long long)leafE,deep,(long long)ops); return 0; }
