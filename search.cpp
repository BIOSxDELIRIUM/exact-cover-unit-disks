// Smallest set of lattice points without an exact cover by open unit disks. Implicit hitting set: X must meet the error set of every family of disks.
// stdin: E F G Rn Rd W H cx cy sym   (|(x,y)|^2 = E x^2+2F xy+G y^2, r^2 = Rn/Rd, window W x H in units of r around the lattice point (cx,cy), sym 0 none, 1 half turn, 2 both mirrors, 3/4 one mirror)
// usage: search SECONDS THREADS PREFIX < config   |   search check points.txt   |   search cert cuts.txt out.txt < config
// build: c++ -std=c++17 -O3 -march=native -DNW=6 -o search search.cpp -lpthread   (NW*64 >= number of points in the window)
#include <cstdio>
#include <unistd.h>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <cstdint>
#include <vector>
#include <array>
#include <map>
#include <set>
#include <unordered_map>
#include <unordered_set>
#include <string>
#include <iostream>
#include <fstream>
#include <sstream>
#include <algorithm>
#include <numeric>
#include <random>
#include <chrono>
#include <atomic>
#include <thread>
#include <mutex>
using namespace std; typedef long long ll; typedef __int128 LL; typedef unsigned long long u64;
#ifndef NW
#define NW 6
#endif
struct BS{u64 w[NW];BS(){memset(w,0,sizeof w);}void set(int i){w[i>>6]|=1ull<<(i&63);}bool get(int i)const{return w[i>>6]>>(i&63)&1;}int cnt()const{int c=0;for(int i=0;i<NW;i++)c+=__builtin_popcountll(w[i]);return c;}bool any()const{u64 a=0;for(int i=0;i<NW;i++)a|=w[i];return a;}bool operator==(const BS&b)const{return !memcmp(w,b.w,sizeof w);}};
static inline BS And(const BS&a,const BS&b){BS r;for(int i=0;i<NW;i++)r.w[i]=a.w[i]&b.w[i];return r;}static inline BS Or(const BS&a,const BS&b){BS r;for(int i=0;i<NW;i++)r.w[i]=a.w[i]|b.w[i];return r;}static inline BS Dif(const BS&a,const BS&b){BS r;for(int i=0;i<NW;i++)r.w[i]=a.w[i]&~b.w[i];return r;}
static inline bool Int(const BS&a,const BS&b){u64 z=0;for(int i=0;i<NW;i++)z|=a.w[i]&b.w[i];return z;}
static inline u64 Hs(const BS&a){u64 h=0x9e3779b97f4a7c15ull;for(int i=0;i<NW;i++){h^=a.w[i];h*=0xff51afd7ed558ccdull;h^=h>>32;}return h;}
typedef vector<pair<int,int>> Pat;
struct Cfg{int E,F,G;ll Rn,Rd;double W,H,cx,cy;int sym;string name;
  vector<Pat> pats;vector<pair<int,int>> pt;vector<array<double,2>> xy;int n;BS all;vector<BS> tr;int nv;vector<int> orb;vector<vector<int>> mem;};
static ll nrm(const Cfg&c,ll x,ll y){return c.E*x*x+2*c.F*x*y+c.G*y*y;}
static void patterns(Cfg&c){ll det=(ll)c.E*c.G-(ll)c.F*c.F;double r2=(double)c.Rn/c.Rd,r=sqrt(r2);int bx=(int)ceil(2*r*sqrt((double)c.G/det))+1,by=(int)ceil(2*r*sqrt((double)c.E/det))+1;set<Pat> S;
  double e1x=sqrt(c.E),e2x=c.F/sqrt(c.E),e2y=sqrt((double)det/c.E);auto X=[&](double x,double y){return array<double,2>{x*e1x+y*e2x,y*e2y};};
  for(int qx=-bx;qx<=bx;qx++)for(int qy=-by;qy<=by;qy++){if(!qx&&!qy)continue;ll d2=nrm(c,qx,qy);if(c.Rd*d2>4*c.Rn)continue;for(int sg=-1;sg<=1;sg+=2){ll Wn=det*(4*c.Rn-c.Rd*d2),Wd=c.Rd*d2;if(Wn==0&&sg>0)continue;Pat I,Ev;
    for(int sx=-bx;sx<=bx;sx++)for(int sy=-by;sy<=by;sy++){ll Sx=2*sx-qx,Sy=2*sy-qy;ll P=nrm(c,Sx,Sy)-d2,Q=sg*2*((ll)qx*Sy-(ll)qy*Sx);int s;if(Q==0||Wn==0)s=P>0?1:P<0?-1:0;else if(P<=0&&Q>0)s=-1;else if(P>=0&&Q<0)s=1;else{LL a=(LL)P*P*Wd,b=(LL)Q*Q*Wn;s=a>b?1:a<b?-1:0;if(P<0)s=-s;}if(s<0)I.push_back({sx,sy});else if(s==0)Ev.push_back({sx,sy});}
    auto q=X(qx,qy);double L=sqrt((double)d2),h=sqrt(max(0.0,r2-d2/4.0));double cx=q[0]/2-sg*q[1]/L*h,cy=q[1]/2+sg*q[0]/L*h;vector<array<double,2>> v;for(auto&s:Ev){auto z=X(s.first,s.second);double a=z[0]-cx,b=z[1]-cy;if(fabs(sqrt(a*a+b*b)-r)>1e-7){fprintf(stderr,"point not on the circle %g\n",sqrt(a*a+b*b)-r);exit(4);}v.push_back({a/r,b/r});}
    vector<double> an;for(auto&z:v){double t=atan2(z[1],z[0]);for(int k=-1;k<=1;k+=2){double u=t+k*M_PI/2;while(u<0)u+=2*M_PI;while(u>=2*M_PI)u-=2*M_PI;an.push_back(u);}}sort(an.begin(),an.end());int m=an.size();for(int i=0;i<m;i++){double nx=i+1<m?an[i+1]:an[0]+2*M_PI;if(nx-an[i]>1e-9)an.push_back((an[i]+nx)/2);}an.push_back(-1);
    for(double t:an){Pat p=I;if(t>=0||t!=-1){if(t!=-1)for(size_t i=0;i<v.size();i++)if(v[i][0]*cos(t)+v[i][1]*sin(t)>1e-8)p.push_back(Ev[i]);}if(p.empty())continue;int mx=1e9,my=1e9;for(auto&z:p){mx=min(mx,z.first);my=min(my,z.second);}for(auto&z:p){z.first-=mx;z.second-=my;}sort(p.begin(),p.end());S.insert(p);}}}
  c.pats.assign(S.begin(),S.end());
  if(c.W<0)return;
  // window
  double RW=c.W*r/2,RH=c.H*r/2;auto C0=X(c.cx,c.cy);int B=60;for(int x=-B;x<=B;x++)for(int y=-B;y<=B;y++){auto z=X(x,y);if(fabs(z[0]-C0[0])<=RW+1e-9&&fabs(z[1]-C0[1])<=RH+1e-9){c.pt.push_back({x,y});c.xy.push_back({(z[0]-C0[0])/r,(z[1]-C0[1])/r});}}c.n=c.pt.size();if(c.n>64*NW){fprintf(stderr,"%s: points %d, too many\n",c.name.c_str(),c.n);c.n=0;return;}
  map<pair<int,int>,int> id;int x0=1e9,x1=-1e9,y0=1e9,y1=-1e9;for(int i=0;i<c.n;i++){id[c.pt[i]]=i;c.all.set(i);x0=min(x0,c.pt[i].first);x1=max(x1,c.pt[i].first);y0=min(y0,c.pt[i].second);y1=max(y1,c.pt[i].second);}
  int w=x1-x0+1,hh=y1-y0+1;vector<int> g(w*hh,-1);for(int i=0;i<c.n;i++)g[(c.pt[i].first-x0)*hh+c.pt[i].second-y0]=i;unordered_map<u64,int> seen;seen.reserve(1<<20);
  for(auto&p:c.pats){int px=0,py=0;for(auto&z:p){px=max(px,z.first);py=max(py,z.second);}for(int tx=x0-px;tx<=x1;tx++)for(int ty=y0-py;ty<=y1;ty++){BS b;for(auto&z:p){int a=z.first+tx-x0,d=z.second+ty-y0;if(a>=0&&a<w&&d>=0&&d<hh){int i=g[a*hh+d];if(i>=0)b.set(i);}}if(!b.any())continue;if(seen.emplace(Hs(b),1).second)c.tr.push_back(b);}}
  // symmetry: 0 none, 1 half turn, 2 both mirrors, 3 mirror x, 4 mirror y
  c.orb.assign(c.n,-1);auto find=[&](double a,double b){for(int i=0;i<c.n;i++)if(fabs(c.xy[i][0]-a)<1e-6&&fabs(c.xy[i][1]-b)<1e-6)return i;return -1;};c.nv=0;for(int i=0;i<c.n;i++)if(c.orb[i]<0){vector<int> m={i};bool ok=true;auto ad=[&](double a,double b){int j=find(a,b);if(j<0)ok=false;else if(std::find(m.begin(),m.end(),j)==m.end())m.push_back(j);};double a=c.xy[i][0],b=c.xy[i][1];if(c.sym==1||c.sym==2)ad(-a,-b);if(c.sym==2||c.sym==3)ad(-a,b);if(c.sym==2||c.sym==4)ad(a,-b);if(!ok){fprintf(stderr,"%s: no such symmetry\n",c.name.c_str());c.n=0;return;}for(int j:m)c.orb[j]=c.nv;c.mem.push_back(m);c.nv++;}}
#ifdef __BMI2__
#include <immintrin.h>
static inline u64 pext(u64 a,u64 m){return _pext_u64(a,m);}
#else
static inline u64 pext(u64 a,u64 m){u64 r=0;int k=0;while(m){u64 b=m&-m;if(a&b)r|=1ull<<k;k++;m^=b;}return r;}
#endif
#define SW 3
struct SB{u64 w[SW];SB(){memset(w,0,sizeof w);}bool any()const{return w[0]|w[1]|w[2];}bool get(int i)const{return w[i>>6]>>(i&63)&1;}bool operator==(const SB&b)const{return w[0]==b.w[0]&&w[1]==b.w[1]&&w[2]==b.w[2];}};
static inline bool I3(const SB&a,const SB&b){return (a.w[0]&b.w[0])|(a.w[1]&b.w[1])|(a.w[2]&b.w[2]);}
static inline SB D3(const SB&a,const SB&b){SB r;for(int i=0;i<SW;i++)r.w[i]=a.w[i]&~b.w[i];return r;}
static inline u64 H3(const SB&a){u64 h=0x9e3779b97f4a7c15ull;for(int i=0;i<SW;i++){h^=a.w[i];h*=0xff51afd7ed558ccdull;h^=h>>32;}return h;}
struct Orc{const Cfg&C;vector<SB> xt;vector<int> head,nx;vector<int> tab;mt19937_64&rng;long nodes=0;vector<vector<int>> sols;int K;vector<vector<int>> cand;vector<int> st;vector<int> empt;vector<u64> dead;long lim;bool cut=false;atomic<int>*stop=nullptr;int stopv=0;
  Orc(const Cfg&c,mt19937_64&r):C(c),nx(c.tr.size()),tab(1<<21,-1),rng(r),cand(64),dead(1<<20,0){}
  void dfs(int lv,const SB&rem){if((int)sols.size()>=K)return;if(!rem.any()){sols.push_back(st);return;}u64 key=H3(rem);if(lv>1){if(dead[key&((1<<20)-1)]==key)return;}if(++nodes>lim){cut=true;return;}size_t s0=sols.size();auto&L=cand[lv];u64 pl[20][SW];memset(pl,0,sizeof pl);int top=0;for(int id:L){u64 c[SW];const u64*b=xt[id].w;for(int i=0;i<SW;i++)c[i]=b[i];for(int q=0;q<20;q++){u64 an=0;for(int i=0;i<SW;i++){u64 t=pl[q][i]&c[i];pl[q][i]^=c[i];c[i]=t;an|=t;}if(q>top)top=q;if(!an)break;}}
    int bp=-1,bc=1<<30;for(int i=0;i<SW;i++){u64 z=rem.w[i];while(z){int j=__builtin_ctzll(z);z&=z-1;int v=0;for(int q=top;q>=0;q--)v=2*v+(pl[q][i]>>j&1);if(v<bc){bc=v;bp=64*i+j;}}}if(bc==0){dead[key&((1<<20)-1)]=key;return;}
    auto&N=cand[lv+1];vector<int> br;br.reserve(bc);for(int id:L)if(xt[id].get(bp))br.push_back(id);if(K<1000000&&br.size()>1){for(size_t i=br.size()-1;i>0;i--)swap(br[i],br[rng()%(i+1)]);}
    for(int id:br){const SB&t=xt[id];SB r2=D3(rem,t);if(lv>0&&r2.any()){u64 k2=H3(r2);if(dead[k2&((1<<20)-1)]==k2)continue;}N.clear();for(int j:L)if(!I3(xt[j],t))N.push_back(j);st.push_back(id);dfs(lv+1,r2);st.pop_back();if((int)sols.size()>=K||cut)return;}if(sols.size()==s0)dead[key&((1<<20)-1)]=key;}
  int solve(const BS&X,int k,long limit){K=k;lim=limit;cut=false;fill(dead.begin(),dead.end(),0);nodes=0;sols.clear();xt.clear();head.clear();st.clear();empt.clear();fill(tab.begin(),tab.end(),-1);const int TM=(1<<21)-1;int T=C.tr.size();int off[NW],tot=0;for(int i=0;i<NW;i++){off[i]=tot;tot+=__builtin_popcountll(X.w[i]);}if(tot>64*SW){fprintf(stderr,"X too large %d\n",tot);exit(5);}
    auto pack=[&](const BS&b){SB r;for(int i=0;i<NW;i++)if(X.w[i]){u64 v=pext(b.w[i],X.w[i]);if(!v)continue;int o=off[i];r.w[o>>6]|=v<<(o&63);if((o&63)&&(o>>6)+1<SW)r.w[(o>>6)+1]|=v>>(64-(o&63));}return r;};
    for(int t=0;t<T;t++){SB b=pack(C.tr[t]);if(!b.any()){empt.push_back(t);continue;}u64 h=H3(b)&TM;while(tab[h]>=0&&!(xt[tab[h]]==b))h=(h+1)&TM;if(tab[h]<0){tab[h]=xt.size();xt.push_back(b);head.push_back(-1);}nx[t]=head[tab[h]];head[tab[h]]=t;}
    cand[0].resize(xt.size());iota(cand[0].begin(),cand[0].end(),0);SB all;for(int i=0;i<tot;i++)all.w[i>>6]|=1ull<<(i&63);dfs(0,all);return sols.size();}
  BS viol(const vector<int>&F){vector<int> u;for(int f:F){int t=head[f],k=0,p=t;for(int z=t;z>=0;z=nx[z])if(rng()%(++k)==0)p=z;u.push_back(p);}auto ev=[&](int skip,BS&o,BS&w){o=BS();w=BS();for(size_t i=0;i<u.size();i++)if((int)i!=skip){w=Or(w,And(o,C.tr[u[i]]));o=Or(o,C.tr[u[i]]);}};
    bool ch=true;int best=1<<30;while(ch){ch=false;for(size_t i=0;i<u.size();i++){BS o,w;ev(i,o,w);int bz=u[i],bb=1<<30;auto tryz=[&](int z){const BS&t=C.tr[z];int c=0;for(int q=0;q<NW;q++){u64 tw=w.w[q]|(o.w[q]&t.w[q]),on=o.w[q]|t.w[q];c+=__builtin_popcountll(C.all.w[q]&~(on&~tw));}if(c<bb){bb=c;bz=z;}};if(i<F.size())for(int z=head[F[i]];z>=0;z=nx[z])tryz(z);else tryz(u[i]);if(bb<best){best=bb;ch=true;}u[i]=bz;}
      if(!ch&&!empt.empty()&&u.size()<20){BS o,w;ev(-1,o,w);int bz=-1,bb=best;int tot=empt.size(),lim2=min(tot,6000);for(int q0=0;q0<lim2;q0++){int z=tot<=6000?empt[q0]:empt[rng()%tot];const BS&t=C.tr[z];int c=0;for(int q=0;q<NW;q++){u64 tw=w.w[q]|(o.w[q]&t.w[q]),on=o.w[q]|t.w[q];c+=__builtin_popcountll(C.all.w[q]&~(on&~tw));}if(c<bb){bb=c;bz=z;}}if(bz>=0){u.push_back(bz);best=bb;ch=true;}}}
    BS o,w;ev(-1,o,w);return Dif(C.all,Dif(o,w));}};
static mutex mx,gm;static vector<vector<int>> GC;static atomic<int> GV(1<<30);static int gbest=1<<30;static string pref;
static void work(Cfg&C,double sec,u64 seed,int&res,vector<int>&resX){mt19937_64 rng(seed);Orc O(C,rng);int nv=C.nv;vector<int> cost(nv);for(int v=0;v<nv;v++)cost[v]=C.mem[v].size();vector<vector<int>> cv;vector<vector<int>> vc(nv);vector<int> hit,W;vector<long> sc(nv,0),ts(nv,0);vector<char> in(nv,0),can(nv,1);vector<int> un,pos;int cur=0;unordered_set<u64> seen;auto t0=chrono::steady_clock::now();auto el=[&]{return chrono::duration<double>(chrono::steady_clock::now()-t0).count();};long it=0,oc=0;int best=1<<30;
  auto putcut=[&](const vector<int>&a){int c=cv.size();int h=0,l=-1;for(int v:a){vc[v].push_back(c);if(in[v]){h++;l=v;}}cv.push_back(a);hit.push_back(h);W.push_back(1);pos.push_back(-1);if(h==0){pos[c]=un.size();un.push_back(c);for(int v:a)sc[v]++;}else if(h==1)sc[l]++;};
  size_t gi=0;vector<BS> cb;long absorbed=0;auto rebuild=[&]{hit.assign(cv.size(),0);pos.assign(cv.size(),-1);un.clear();for(auto&z:vc)z.clear();fill(sc.begin(),sc.end(),0);for(size_t c=0;c<cv.size();c++){int h=0,l=-1;for(int v:cv[c]){vc[v].push_back(c);if(in[v]){h++;l=v;}}hit[c]=h;if(!h){pos[c]=un.size();un.push_back(c);for(int v:cv[c])sc[v]+=W[c];}else if(h==1)sc[l]+=W[c];}};
  auto absorb=[&](const vector<vector<int>>&t){vector<char> dd(cv.size(),0);bool any=false;size_t old=cv.size();vector<vector<int>> nw;vector<BS> nb;for(auto&a:t){BS q;for(int v:a)q.set(v);if(!seen.insert(Hs(q)).second)continue;bool dom=false;for(size_t c=0;c<old&&!dom;c++){if(dd[c])continue;u64 x=0,y=0;for(int w=0;w<NW;w++){x|=cb[c].w[w]&~q.w[w];y|=q.w[w]&~cb[c].w[w];}if(!x)dom=true;else if(!y){dd[c]=1;any=true;}}for(size_t c=0;c<nb.size()&&!dom;c++){u64 x=0;for(int w=0;w<NW;w++)x|=nb[c].w[w]&~q.w[w];if(!x)dom=true;}if(dom){absorbed++;continue;}nw.push_back(a);nb.push_back(q);}
    if(any){vector<vector<int>> k;vector<int> kw;vector<BS> kb;for(size_t c=0;c<old;c++)if(!dd[c]){k.push_back(move(cv[c]));kw.push_back(W[c]);kb.push_back(cb[c]);}cv.swap(k);W.swap(kw);cb.swap(kb);for(size_t c=0;c<nw.size();c++){cv.push_back(nw[c]);W.push_back(1);cb.push_back(nb[c]);}rebuild();}else for(size_t c=0;c<nw.size();c++){cb.push_back(nb[c]);putcut(nw[c]);}};
  auto import=[&]{vector<vector<int>> t;{lock_guard<mutex> g(gm);for(;gi<GC.size();gi++)t.push_back(GC[gi]);}absorb(t);};
  vector<vector<int>> mir;{auto fnd=[&](double a,double b){for(int i=0;i<C.n;i++)if(fabs(C.xy[i][0]-a)<1e-6&&fabs(C.xy[i][1]-b)<1e-6)return i;return -1;};for(int q=1;q<4;q++){vector<int> p(C.n);bool ok=true;for(int i=0;i<C.n&&ok;i++){p[i]=fnd(q&1?-C.xy[i][0]:C.xy[i][0],q&2?-C.xy[i][1]:C.xy[i][1]);if(p[i]<0)ok=false;}if(ok)mir.push_back(p);}}
  auto addone=[&](const BS&V){vector<int> a;BS q;for(int i=0;i<C.n;i++)if(V.get(i)&&!q.get(C.orb[i])){q.set(C.orb[i]);a.push_back(C.orb[i]);}{lock_guard<mutex> g(gm);GC.push_back(a);}};
  auto addcut=[&](const BS&V){addone(V);if(C.sym==2)return;for(auto&p:mir){BS Q;for(int i=0;i<C.n;i++)if(V.get(i))Q.set(p[i]);addone(Q);}};
  auto dummy=[&]{};(void)dummy;

  auto add=[&](int v){in[v]=1;cur+=cost[v];long s=0;for(int c:vc[v]){int h=++hit[c];if(h==1){int p=pos[c];un[p]=un.back();pos[un[p]]=p;un.pop_back();pos[c]=-1;for(int u:cv[c])if(u!=v){sc[u]-=W[c];can[u]=1;}s+=W[c];}else if(h==2){for(int u:cv[c])if(u!=v&&in[u]){sc[u]-=W[c];break;}}}sc[v]=s;ts[v]=it;};
  auto rem=[&](int v){in[v]=0;can[v]=0;cur-=cost[v];long s=0;for(int c:vc[v]){int h=--hit[c];if(h==0){pos[c]=un.size();un.push_back(c);for(int u:cv[c])if(u!=v){sc[u]+=W[c];can[u]=1;}s+=W[c];}else if(h==1){for(int u:cv[c])if(u!=v&&in[u]){sc[u]+=W[c];break;}}}sc[v]=s;ts[v]=it;};
  auto worst=[&](int tb){int b=-1;for(int v=0;v<nv;v++)if(in[v]&&v!=tb){if(b<0){b=v;continue;}long x=sc[v]*cost[b],y=sc[b]*cost[v];if(x<y||(x==y&&ts[v]<ts[b]))b=v;}return b;};
  auto bs=[&]{BS X;for(int v=0;v<nv;v++)if(in[v])for(int i:C.mem[v])X.set(i);return X;};int last=-1;long S=2000;int vb=1<<30;vector<char> bi(nv,0);int bc=1<<30;
  auto bump=[&]{for(int q:un){W[q]++;for(int u:cv[q])sc[u]++;}};
  auto pickv=[&]{int c=un[rng()%un.size()],b=-1;for(int v:cv[c])if(can[v]&&!in[v]){if(b<0){b=v;continue;}long x=sc[v]*cost[b],y=sc[b]*cost[v];if(x>y||(x==y&&ts[v]<ts[b]))b=v;}if(b<0)b=cv[c][rng()%cv[c].size()];return b;};
  auto prune=[&]{for(;;){int b=-1;for(int v=0;v<nv;v++)if(in[v]&&sc[v]==0&&(b<0||cost[v]>cost[b]))b=v;if(b<0)return;rem(b);}};
  auto keep=[&]{bc=cur;bi=in;};
  // small set that meets all known cuts, heuristic; strictly smaller than cap
  auto pool=[&](int cap,long lim){bc=cap;long no=0;while(no<lim&&el()<sec){it++;no++;if(un.empty()){prune();if(cur<bc){keep();no=0;}int v=worst(-1);if(v<0)return;rem(v);}
      while(cur>=bc){int v=worst(last);if(v<0)break;rem(v);}int v=worst(last);if(v>=0)rem(v);
      while(!un.empty()){int b=pickv();if(bc<(1<<30)&&cur+cost[b]>=bc)break;add(b);last=b;bump();}if(!un.empty())bump();}};
  auto load=[&](const vector<char>&z){for(int v=0;v<nv;v++){if(in[v]&&!z[v])rem(v);}for(int v=0;v<nv;v++)if(!in[v]&&z[v])add(v);};
  for(int v=0;v<nv;v++)if(rng()%5==0)add(v);
  {BS X=bs();int s=O.solve(X,24,1L<<40);if(!s){vb=cur;}for(auto&f:O.sols){BS V=O.viol(f);int nb=V.cnt();for(int r=0;r<3;r++){BS V2=O.viol(f);int n2=V2.cnt();if(n2<nb){nb=n2;V=V2;}}if(!V.any()){res=-1;return;}addcut(V);}}
  double tl=0,tp=30,ts2=300;const bool lead=seed%24==atoi(getenv("LEAD")?getenv("LEAD"):"0");(void)lead;static atomic<int> who(0);const int me=who++;while(el()<sec){import();if(me==0&&el()>ts2){ts2=el()+300;ofstream f(pref+"_cuts.tmp");for(auto&z:cv){for(int v:z)f<<v<<' ';f<<'\n';}f.close();rename((pref+"_cuts.tmp").c_str(),(pref+"_cuts.txt").c_str());}if(me==0&&el()>tp){tp=el()+60;lock_guard<mutex> g(mx);printf("  t=%.0f level %d, shared cuts %zu, own %zu, absorbed %ld, oracle calls %ld, valid %d\n",el(),bc,GC.size(),cv.size(),absorbed,oc,GV.load());fflush(stdout);}vb=min(vb,GV.load());pool(vb,S);if(bc>=vb){S=min(S*2,400000L);if(el()-tl>sec/3){/* restart, keep the cuts */for(int v=0;v<nv;v++)if(in[v]&&rng()%2)rem(v);tl=el();S=4000;}continue;}
    load(bi);BS X=bs();oc++;int s=O.solve(X,16,1L<<40);if(s){for(auto&f:O.sols){BS V=O.viol(f);int nb=V.cnt();for(int r=0;r<3;r++){BS V2=O.viol(f);int n2=V2.cnt();if(n2<nb){nb=n2;V=V2;}}if(!V.any()){res=-1;return;}addcut(V);}
      continue;}
    vb=cur;{int g=GV.load();while(vb<g&&!GV.compare_exchange_weak(g,vb));}tl=el();S=4000;res=vb;resX.clear();for(int i=0;i<C.n;i++)if(X.get(i))resX.push_back(i);{lock_guard<mutex> g(mx);printf("  valid %d  %s  t=%.0f oracle calls %ld cuts %zu\n",vb,C.name.c_str(),el(),oc,cv.size());if(vb<gbest){gbest=vb;printf("PROVED %d  %s\n",vb,C.name.c_str());ofstream f(pref+"_"+to_string(vb)+".txt");f<<C.E<<" "<<C.F<<" "<<C.G<<" "<<C.Rn<<" "<<C.Rd<<"\n";for(int i:resX)f<<C.pt[i].first<<" "<<C.pt[i].second<<"\n";}fflush(stdout);}}
  {lock_guard<mutex> g(mx);printf("  end %s: oracle calls %ld, cuts %zu, steps %ld, level %d\n",C.name.c_str(),oc,cv.size(),it,bc);}
}
static int check(int ac,char**av){ifstream f(av[2]);Cfg c;f>>c.E>>c.F>>c.G>>c.Rn>>c.Rd;vector<pair<int,int>> P;int x,y;while(f>>x>>y)P.push_back({x,y});c.W=c.H=0;c.cx=c.cy=0;c.sym=0;c.name=av[2];int x0=1e9,x1=-1e9,y0=1e9,y1=-1e9;for(auto&p:P){x0=min(x0,p.first);x1=max(x1,p.first);y0=min(y0,p.second);y1=max(y1,p.second);}
  // window: exactly the points of the set
  c.W=c.H=-1;auto t0=chrono::steady_clock::now();patterns(c);c.pt=P;c.n=P.size();c.tr.clear();map<pair<int,int>,int> id;for(int i=0;i<c.n;i++)id[P[i]]=i;unordered_set<u64> seen;for(auto&p:c.pats){int px=0,py=0;for(auto&z:p){px=max(px,z.first);py=max(py,z.second);}for(int tx=x0-px;tx<=x1;tx++)for(int ty=y0-py;ty<=y1;ty++){BS b;for(auto&z:p){auto it=id.find({z.first+tx,z.second+ty});if(it!=id.end())b.set(it->second);}if(b.any()&&seen.insert(Hs(b)).second)c.tr.push_back(b);}}
  double g=chrono::duration<double>(chrono::steady_clock::now()-t0).count();mt19937_64 rng(1);Orc O(c,rng);BS X;for(int i=0;i<c.n;i++)X.set(i);t0=chrono::steady_clock::now();int s=O.solve(X,1000000,1L<<50);printf("points %d, patterns %zu, traces %zu, setup %.1f s, exact covers %d, nodes %ld, time %.1f s\n",c.n,c.pats.size(),c.tr.size(),g,s,O.nodes,chrono::duration<double>(chrono::steady_clock::now()-t0).count());return 0;}
/* certificate: for every cut an explicit family of disks that covers each point outside the cut exactly once */
static int cert(char**av){string line;getline(cin,line);istringstream s(line);Cfg c;s>>c.E>>c.F>>c.G>>c.Rn>>c.Rd>>c.W>>c.H>>c.cx>>c.cy>>c.sym;c.sym=0;patterns(c);mt19937_64 rng(7);Orc O(c,rng);ifstream f(av[2]);ofstream o(av[3]);o<<c.E<<" "<<c.F<<" "<<c.G<<" "<<c.Rn<<" "<<c.Rd<<"\n";for(auto&p:c.pt)o<<c.n<<" "<<p.first<<" "<<p.second<<"\n";string l;int ok=0,bad=0;
  int part=getenv("PART")?atoi(getenv("PART")):0,parts=getenv("PARTS")?atoi(getenv("PARTS")):1,ln=0;while(getline(f,l)){if(ln++%parts!=part)continue;istringstream q(l);BS V;int v;bool any=false;while(q>>v){V.set(v);any=true;}if(!any)continue;BS X=Dif(c.all,V);bool done=false;for(int tr=0;tr<40&&!done;tr++){if(!O.solve(X,1,1L<<40))break;auto&F=O.sols[0];vector<int> u;for(int z:F){int t=O.head[z];u.push_back(t);}/* any trace with the same intersection with X will do: outside X everything is allowed */done=true;o<<"C";for(int i=0;i<c.n;i++)if(V.get(i))o<<" "<<i;o<<" |";for(int t:u){o<<" ";for(int w=0;w<(c.n+63)/64;w++){char b[20];snprintf(b,20,"%016llx",(unsigned long long)c.tr[t].w[w]);o<<b;if(w+1<(c.n+63)/64)o<<".";}}o<<"\n";}if(done)ok++;else bad++;}
  printf("certified %d, without cover %d\n",ok,bad);return bad;}
int main(int ac,char**av){if(ac==4&&!strcmp(av[1],"cert"))return cert(av);if(ac==3&&!strcmp(av[1],"check"))return check(ac,av);double sec=atof(av[1]);int nt=atoi(av[2]);pref=av[3];string line;getline(cin,line);istringstream s(line);static Cfg c;s>>c.E>>c.F>>c.G>>c.Rn>>c.Rd>>c.W>>c.H>>c.cx>>c.cy>>c.sym;c.name=line;patterns(c);printf("patterns %zu, traces %zu, points %d, variables %d\n",c.pats.size(),c.tr.size(),c.n,c.nv);fflush(stdout);if(!c.n)return 1;
  if(getenv("CUTS")){ifstream f(getenv("CUTS"));string l;while(getline(f,l)){istringstream q(l);vector<int> z;int v;while(q>>v)z.push_back(v);if(!z.empty())GC.push_back(z);}printf("loaded cuts %zu\n",GC.size());}
  vector<thread> T;for(int t=0;t<nt;t++)T.emplace_back([&,t]{int r=1<<30;vector<int> X;work(c,sec,987654321*(t+1)+time(0),r,X);if(r==-1){printf("the whole window has an exact cover\n");fflush(stdout);_exit(0);}});for(auto&t:T)t.join();printf("RESULT %s: %d, cuts %zu\n",line.c_str(),GV.load(),GC.size());}
