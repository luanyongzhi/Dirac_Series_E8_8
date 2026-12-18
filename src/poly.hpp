#pragma once
#include "regular.hpp"
namespace e8{
// Checked during the build with signed overflow traps. Degrees <=32 in E8.
struct Poly{
 int n=0,a[35]{};
 int at(int k)const{return k>=0&&k<n?a[k]:0;}
 bool operator==(const Poly&b)const{return n==b.n&&equal(a,a+n,b.a);}
 void trim(){while(n&&!a[n-1])n--;}
 void ensure(int k){assert(k<=35);while(n<k)a[n++]=0;}
 void put(int k,int v){ensure(k+1);a[k]=v;trim();}
 void add(const Poly&b,int scale=1,int shift=0){
  if(!b.n||!scale)return;
  assert(this!=&b&&shift>=0);ensure(shift+b.n);
  for(int t=0;t<b.n;t++)a[t+shift]+=b.a[t]*scale;
  trim();
 }
 int eval(int q=1)const{int v=0;for(int i=n-1;i>=0;i--)v=q*v+a[i];return v;}
 bool pos()const{for(int i=0;i<n;i++)if(a[i]<0)return false;return true;}
 U key()const{
  U h=n;
  for(int i=0;i<n;i++)h=(h^a[i])*1099511628211ull;
  return h;
 }
 string show()const{string k;for(int i=0;i<n;i++)k+=to_string(a[i])+",";return "["+k+"]";}
};
#ifdef PACKED_E8
#include "large.hpp"
#else
struct Pool{
 vector<int> data;
 unordered_map<U,int> where;
 int largest=0;
 Pool(){data={0,1,1};}
 int intern(const Poly&p){
  assert(p.n&&p.pos());
  if(p.n==1&&p.a[0]==1)return 1;
  U h=p.key();
  while(true){
   assert(data.size()<(1U<<31)-50);
   auto w=where.try_emplace(h,int(data.size()));
   if(w.second){
    data.push_back(p.n);data.insert(data.end(),p.a,p.a+p.n);
    largest=max(largest,*max_element(p.a,p.a+p.n));
    return w.first->second;
   }
   int i=w.first->second;
   if(data[i]==p.n&&equal(p.a,p.a+p.n,data.begin()+i+1))return i;
   h++;
  }
 }
 Poly get(int k)const{Poly r;r.n=data[k];copy_n(data.data()+k+1,r.n,r.a);return r;}
};
#endif
struct Col{
 vector<pair<int,int>> v,mu;
};
struct Orbit{
 // Compress equal coefficients only. An ascent of type II is left intact.
 vector<int> up,next;
 vector<int> sizes;
 int n=0;
 void build(const Graph&g,int mask){
  int N=g.v.size();
  up.resize(N);next.assign(N,-1);sizes.resize(g.levels.size());
  for(int l=int(g.levels.size())-1;l>=0;l--)for(int i:g.levels[l]){
   auto&u=g.v[i];
   if(u.kill&mask){up[i]=-1;continue;}
   int j=i;
   for(int z=mask&~u.desc;z;z&=z-1){
    auto[t,b,c]=u.a[__builtin_ctz(z)];
    if(t==4){j=b;break;}
    if(t==6){j=c;break;}
    assert(t==7);
   }
   if(j==i){up[i]=i;sizes[l]++;n++;}
   else{
    assert(g.v[j].m==l+1);
    int h=up[i]=up[j];
    if(h>=0){next[i]=next[h];next[h]=i;}
   }
  }
 }
};
struct KL{
 const Graph&g;int N;
 deque<Col> cols;
 Pool pool;
 array<Orbit,256> masks;
 vector<int> active,ref;
 vector<Poly> buf;
 vector<uint8_t> touch,busy;
 I built=0,mass=0,edges=0,splits=0,fullpairs=0,peak=0,operations=0;
 bool strict,reverse;
 I lastShown=-1;
 int width=256;
 bool compressed_strip=getenv("COMPACT_STRIP");
 KL(const Graph&G,bool test=false,bool rev=false):g(G),N(g.v.size()),cols(N),ref(N),buf(N),touch(N),busy(N),strict(test),reverse(rev){}
 Orbit&orb(int y){
  int m=g.v[y].desc;
  auto&r=masks[m];if(r.up.empty())r.build(g,m);
  return r;
 }
 template<class F>void expand(int y,F fn){
  if(g.fill||(width<128&&!compressed_strip)){
   for(auto [p,k]:cols[y].v)fn(p,pool.get(k));
   return;
  }
  auto&nx=orb(y).next;
  for(auto [p,k]:cols[y].v){
   Poly a=pool.get(k);
   for(int i=p;i!=-1;i=nx[i])if(width>=128||g.v[y].m-g.v[i].m<=width)fn(i,a);
  }
 }
 void grow(){
  if(g.v.size()<=size_t(N))return;
  N=max(2*N+8,int(g.v.size()));
  cols.resize(N);busy.resize(N);buf.resize(N);touch.resize(N);
 }
 Poly&acc(int i){
  if(i>=N)grow();
  if(!touch[i]){touch[i]=1;active.push_back(i);}
  return buf[i];
 }
 void clear(){
  for(int i:active){buf[i].n=0;touch[i]=0;}
  active.clear();
 }
 void save(int y,bool all){
  auto&v=g.v;int m=v[y].m;
  grow();
  auto&u=cols[y];
  if(g.fill||(width<128&&!compressed_strip)){
   assert(u.v.empty()&&buf[y].n==1&&buf[y].a[0]==1);
   for(int i:active)if(buf[i].n){
    auto&p=buf[i];assert(p.pos()&&(i==y||v[i].m+2*(p.n-1)<m));
    u.v.emplace_back(i,pool.intern(p));
    if(v[i].m+2*p.n-1==m)u.mu.emplace_back(i,p.a[p.n-1]);
   }
   mass+=u.v.size();edges+=u.mu.size();built++;
   return;
  }
  auto&o=orb(y);
  assert(u.v.empty()&&buf[y].n==1&&buf[y].a[0]==1);
  size_t count=0;
  for(int i:active){
   Poly&a=buf[i];if(!a.n)continue;
   if(!a.pos()||!(i==y||v[i].m+2*(a.n-1)<m)){
    cerr<<"invalid "<<y<<" "<<i<<" "<<m<<" "<<v[i].m<<" "<<a.show()<<endl;abort();
   }
   if(o.up[i]==i){
    u.v.emplace_back(i,pool.intern(a));
    if(v[i].m+2*a.n-1==m)u.mu.emplace_back(i,a.a[a.n-1]);
    if(all)for(int x=i;x!=-1;x=o.next[x])if(m-v[x].m<=width)assert(buf[x]==a);
    ++count;
   }else if(all)assert(o.up[i]>=0&&a==buf[o.up[i]]);
  }
  for(int x=o.next[y];x!=-1;x=o.next[x])if(v[x].m+1==m)u.mu.emplace_back(x,1);
  assert(count&&o.up[y]==y);
  u.v.shrink_to_fit();u.mu.shrink_to_fit();
  mass+=count;peak=max(peak,I(count));edges+=u.mu.size();built++;
 }
 void subtract(int z,int a,int k,const Orbit*o){
  if(!o||cols[z].v.size()*3<=active.size()){
   expand(z,[&](int i,const Poly&p){if(!o||o->up[i]==i){acc(i).add(p,-a,k);operations++;}});
  }else{
   for(auto [i,id]:cols[z].v)ref[i]=id;
   auto&u=orb(z).up;
   for(int i:active){
    int w=u[i];
    if(w>=0&&ref[w]){
     Poly p=pool.get(ref[w]);buf[i].add(p,-a,k);operations++;
    }
   }
   for(auto [i,id]:cols[z].v)ref[i]=0;
  }
 }
 void separate(int y,int other);
 void solve(int y){
  g.ready(y);grow();if(!cols[y].v.empty())return;
  #ifdef SHOW_PROGRESS
  if(built%10000==0&&lastShown!=built){lastShown=built;cerr<<"constructed "<<built<<" sparse "<<mass<<" edges "<<edges<<" ring "<<pool.where.size()<<" CPU "<<double(clock())/CLOCKS_PER_SEC<<endl;}
  #endif
  assert(!busy[y]&&active.empty());busy[y]=1;
  auto&v=g.v;int m=v[y].m;
  if(!m&&!g.fill){
   acc(y).put(0,1);save(y,true);clear();busy[y]=0;return;
  }
  int j=-1,rank=INT_MAX,x=-1,twin=-1;
  for(int i:g.simple){
   auto[t,b,c]=v[y].a[i];
   if(!(t==0||t==2||t==3))continue;
   g.pair_ready(y,i);if(t==3)g.ready(b);grow();int w=t==0?b:c;
   if(t==2&& !cols[v[c].a[i].b].v.empty())w=v[c].a[i].b;
   int score=(t==3?10000:0)+(cols[w].v.empty()?1000:0)+t*10+(reverse?7-i:i);
   if(t==3&&cols[b].v.empty()){
    bool direct=false;
    for(int k:g.simple)direct|=v[b].a[k].t==0||v[b].a[k].t==2;
    score+=direct?4000:6000;
   }
   if(score<rank){rank=score;x=w;j=i;twin=t==3?b:-1;}
  }
  if(x<0&&g.fill){
   g.minimum(y);acc(y).put(0,1);save(y,true);clear();busy[y]=0;return;
  }
  assert(x>=0&&v[x].m+1==m);
  solve(x);
  bool split=false;
  if(twin>=0&&cols[twin].v.empty()){
   split=true;
   for(int k:g.simple)if(v[twin].a[k].t==0||v[twin].a[k].t==2)split=false;
   if(!split)solve(twin);
  }
  vector<array<int,3>> correction;
  for(auto [i,a]:cols[x].mu){g.ready(i);if(v[i].desc>>j&1){
   assert(v[i].m<m&&(m-v[i].m)%2==0);solve(i);
   correction.push_back({i,a,(m-v[i].m)/2});}
  }
  if(!cols[y].v.empty()){busy[y]=0;return;}
  if(twin>=0&&!cols[twin].v.empty())split=false;
  Orbit*o=split||strict||g.fill||(width<128&&!compressed_strip)?nullptr:&orb(y);
  assert(active.empty());
  expand(x,[&](int r,const Poly&p){
   g.action(r,j,[&](int i,int a,int k){
    if(!o||o->up[i]==i){acc(i).add(p,a,k);operations++;}
   });
  });
  for(auto[i,a,k]:correction)subtract(i,a,k,o);
  auto clip=[&](){
   if(width<128)for(int i:active)if(m-v[i].m>width)buf[i].n=0;
  };
  if(split){clip();splits++;separate(y,twin);}
  else{
   if(twin>=0){fullpairs++;subtract(twin,1,0,o);}
   clip();save(y,strict);clear();
  }
  busy[y]=0;
 }
};
}
