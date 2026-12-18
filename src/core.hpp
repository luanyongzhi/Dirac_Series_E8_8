#pragma once
// Integral E8 coordinates. All matrices store the images of fundamental weights.
// Torus factors have simple coroot coordinates. No Atlas library is linked.
#include <bits/stdc++.h>
#include <zlib.h>
#ifdef NDEBUG
#error "These tests require assertions."
#endif
namespace e8{
using namespace std;
using V=array<int,8>;
using U=uint64_t;
using I=long long;
constexpr V one{1,1,1,1,1,1,1,1},rc{46,68,91,135,110,84,57,29};
constexpr int ALL=255;
inline V scale(V a,int k){for(auto&t:a)t*=k;return a;}
inline V half(V a){for(auto&t:a){assert(t%2==0);t/=2;}return a;}
inline V plusv(V a,const V&b,int n=1){for(int i=0;i<8;i++)a[i]+=n*b[i];return a;}
inline int dot(const V&a,const V&b){int z=0;for(int i=0;i<8;i++)z+=a[i]*b[i];return z;}
inline int parity(const V&a){int v=0;for(int i=0;i<8;i++)v|=(a[i]&1)<<i;return v;}
inline int mask(const V&a){int v=0;for(int i=0;i<8;i++)v|=(a[i]!=0)<<i;return v;}
inline V unit(int j){V a{};a[j]=1;return a;}
inline string str(const V&a){string s="[";for(int i=0;i<8;i++){if(i)s+=",";s+=to_string(a[i]);}return s+"]";}
inline U pack(const V&a){U z=0;for(int i=0;i<8;i++){assert(a[i]>=-128&&a[i]<128);z=(z<<8)+(a[i]+128);}return z;}
inline void numbers(const string&s,vector<int>&v){
 v.clear();const char*c=s.c_str();
 while(*c){
  while(*c&&(*c<'0'||*c>'9')&&*c!='-')c++;
  if(!*c)break;
  bool neg=*c=='-';if(neg)c++;
  int n=0;assert(*c>='0'&&*c<='9');
  while(*c>='0'&&*c<='9'){n=n*10+*c-'0';c++;}v.push_back(neg?-n:n);
 }
}
template<class F>void lines(string p,const string&pre,F f){
 gzFile g=gzopen(p.c_str(),"rb");assert(g);
 gzbuffer(g,1<<18);
 char block[1<<15];string l;
 while(gzgets(g,block,sizeof(block))){
  l+=block;
  if(l.back()=='\n'){if(l.compare(0,pre.size(),pre)==0)f(l);l.clear();}
 }
 assert(l.empty()&&gzeof(g));int r=gzclose(g);assert(r==Z_OK);
}
inline V take(const vector<int>&v,int j){V a;assert((int)v.size()>=j+8);copy_n(v.data()+j,8,a.begin());return a;}
struct Binary{
 int row[8]{};
 void add(int m){
  for(int i=7;i>=0;i--)if(m>>i&1){
   if(row[i])m^=row[i];
   else{row[i]=m;return;}
  }
 }
 int reduce(int m)const{for(int i=7;i>=0;i--)if(m>>i&1)m^=row[i];return m;}
};
struct Root {V a,b;int supp;}; // weight and simple coefficients
V C[8],rho2[256],cor2[256];vector<Root> roots;vector<int> pos[256];
unordered_map<U,int> rootidx;
inline V reflect(const V&v,int i,int shift=0){return plusv(v,C[i],-v[i]-shift);}
void rootdata(){
 for(int j=0;j<8;j++)C[j]=scale(unit(j),2);
 for(auto [a,b]:vector<pair<int,int>>{{0,2},{1,3},{2,3},{3,4},{4,5},{5,6},{6,7}})C[a][b]=C[b][a]=-1;
 auto put=[](const V&a,const V&b){
  auto k=pack(a);
  if(!rootidx.count(k)){rootidx[k]=roots.size();roots.push_back({a,b,mask(b)});}
  else assert(roots[rootidx.at(k)].b==b);
 };
 for(int i=0;i<8;i++)put(C[i],unit(i));
 for(size_t i=0;i<roots.size();i++){
  auto r=roots[i];
  for(int j=0;j<8;j++)if(r.a[j]<0)put(reflect(r.a,j),plusv(r.b,unit(j),-r.a[j]));
 }
 assert(roots.size()==120);
 for(int j=0;j<256;j++)for(int i=0;i<120;i++){
  auto&r=roots[i];if(r.supp&~j)continue;
  pos[j].push_back(i);rho2[j]=plusv(rho2[j],r.a);cor2[j]=plusv(cor2[j],r.b);
 }
 assert(half(rho2[255])==one&&half(cor2[255])==rc);
}
struct Invol{
 V mat[8],h;Binary tmod,dmod;int support,real;array<char,8> kind;
 vector<int> flags;
 V act(const V&a)const{
  V w{};for(int j=0;j<8;j++)if(a[j])w=plusv(w,mat[j],a[j]);return w;
 }
 V dual(const V&t)const{V z{};for(int i=0;i<8;i++)z[i]=dot(mat[i],t);return z;}
 void build(){
  h=act(one);support=real=0;
  for(int j=0;j<8;j++){
   assert(act(mat[j])==unit(j));
   if(mat[j]!=unit(j))support|=1<<j;
   dmod.add(parity(mat[j])^(1<<j));
   tmod.add(parity(dual(unit(j)))^(1<<j));
   V v=act(C[j]);int t=dot(v,rc);assert(t);
   assert(rootidx.count(pack(t>0?v:scale(v,-1))));
   if(v==C[j])kind[j]='I';
   else if(plusv(v,C[j])==V{}){kind[j]='R';real|=1<<j;}
   else kind[j]=t>0?'A':'D';
  }
 }
};
struct Edge{int y=-1,c=-1,count=0,inv[2]={-1,-1};char s=0;};
struct Point{int k,res;V f;Edge nb[8];};
vector<Invol> ws;
unordered_map<U,int> invol_idx;vector<Point> xs;
const Invol& theta(int x){return ws[xs[x].k];}
int locate(const V&wr,const V&f){
 auto&w=ws.at(invol_idx.at(pack(wr)));assert(w.h==wr);
 assert(w.dual(f)==f);
 int v=w.tmod.reduce(parity(f));
 for(int x:w.flags)if(xs[x].res==v)return x;
 throw logic_error("absent torus class "+str(wr)+str(f));
}
int crossed(int x,int i){return xs[x].nb[i].y;}
void loadgraph(string D){
 rootdata();
 xs.resize(320206);
 ws.reserve(210000);invol_idx.reserve(210000);
 vector<int> a;int n=0;
 lines(D+"/theta.gz","X|",[&](const string&l){
  numbers(l,a);assert(a.size()==66);
  int x=a[0];assert(x==n);n++;
  Invol w{};for(int j=0;j<8;j++)w.mat[j]=take(a,2+8*j);
  auto it=invol_idx.try_emplace(pack(w.act(one)),int(ws.size()));
  if(it.second){w.build();ws.emplace_back(move(w));}
  auto&v=ws[it.first->second];
  assert(v.support==a[1]);
  for(int j=0;j<8;j++)assert(v.mat[j]==take(a,2+8*j));
  xs[x].k=it.first->second;
 });
 assert(n==320206);n=0;
 lines(D+"/grading_torus.log.gz","TF|",[&](const string&l){
  numbers(l,a);assert(a.size()==19&&a[9]==1&&a[18]==1);
  int x=a[0];assert(n==x);n++;auto&z=xs[x];auto&w=ws[z.k];
  z.f=take(a,1);assert(w.dual(z.f)==z.f&&take(a,10)==w.h);
  z.res=w.tmod.reduce(parity(z.f));
  for(int j:w.flags)assert(xs[j].res!=z.res);
  w.flags.push_back(x);
 });
 assert(n==320206&&xs.front().f==V{}&&theta(0).h==one);
 for(int x=0;x<n;x++){
  auto&z=xs[x];auto&w=theta(x);
  for(int i=0;i<8;i++){
   auto&e=z.nb[i];e.s=w.kind[i];e.y=x;
   V t=z.f;int v=dot(C[i],t);
   if(e.s=='I'){
    if(v%2)e.s='K';
    else{
     e.s='N';e.y=locate(w.h,plusv(t,unit(i)));
     e.c=locate(reflect(w.h,i),plusv(t,unit(i),-v/2));
    }
   }else if(e.s=='A'||e.s=='D'){
    V u=reflect(plusv(w.h,w.act(C[i]),-1),i);
    e.y=locate(u,plusv(t,unit(i),-v));
   }else{
    assert(e.s=='R');
    V u=reflect(w.h,i);
    int b=locate(u,t),c=locate(u,plusv(t,unit(i)));
    e.inv[0]=min(b,c);e.inv[1]=max(b,c);e.count=b==c?1:2;
   }
  }
 }
 vector<int> todo{0};vector<char> seen(n);seen[0]=1;
 auto visit=[&](int y){if(!seen[y]){seen[y]=1;todo.push_back(y);}};
 for(size_t k=0;k<todo.size();k++){
  int x=todo[k];
  for(int i=0;i<8;i++){
   auto&e=xs[x].nb[i];assert(crossed(e.y,i)==x);
   visit(e.y);
   if(e.s=='N'){
    auto&a=xs[e.c].nb[i];assert(a.s=='R'&&a.count==(e.y==x?1:2));
    assert(a.inv[0]==x||a.inv[1]==x);
    visit(e.c);
   }else if(e.s=='R'){
    for(int j=0;j<e.count;j++)assert(xs[e.inv[j]].nb[i].c==x);
   }
  }
 }
 assert(todo.size()==xs.size());
 cerr<<"graph "<<ws.size()<<" involutions, "<<n<<" flags, 120 positive roots\n";
}
struct Region{
 int J,base;
 vector<int> simple,compact;
 map<int,vector<int>> to_base;
 map<pair<int,int>,pair<int,V>> shifts;
 Region(int j,int b):J(j),base(b){
  assert(theta(b).h==one);
  for(int i=0;i<8;i++)if(j>>i&1)simple.push_back(i);
  vector<int> q{b};to_base[b]={};
  for(size_t k=0;k<q.size();k++){
   int x=q[k];
   for(int i:simple){
    int y=crossed(x,i);
    if(!to_base.count(y)){
     q.push_back(y);to_base[y]=to_base.at(x);to_base[y].push_back(i);
    }
   }
  }
  V tt=plusv(cor2[J],xs[b].f,2);
  for(int i:pos[J]){
   int u=dot(roots[i].a,tt);assert(u%2==0);
   if(u%4==0)compact.push_back(i);
  }
 }
 V dominant(V u)const{
  for(int iter=0;iter<256;iter++){
   bool ok=true;
   for(int h:compact){auto&r=roots[h];int m=dot(u,r.b);
    if(m<0){u=plusv(u,r.a,-m);ok=false;break;}}
   if(ok)return u;
  }
  throw logic_error("compact chamber "+str(u));
 }
 V transport(V u,int b)const{
  auto&q=to_base.at(b);
  for(auto i=q.rbegin();i!=q.rend();++i)u=reflect(u,*i);
  return dominant(u);
 }
};
V fold(int x,const V&d,int J){
 auto&w=theta(x);V a=plusv(rho2[J],d,2);return half(plusv(a,w.act(a)));
}
struct Stats{
 I crossing=0,odd=0,split=0,end=0,bottom=0,compact_zero=0,negative=0;
};
struct Term{int x;V d,u;int height;};
template<typename Fn>
void lowest(int x,V d,int J,Stats&st,Fn fn,bool reverse_order=false,int depth=0){
 assert(depth<128);
 for(int round=0;round<512;round++){
  V u=fold(x,d,J);
  bool stay=true;
  for(int j=0;j<8;j++){
   int i=reverse_order?7-j:j;
   if(!((J>>i&1)&&u[i]<=0))continue;
   auto&r=xs[x].nb[i];
   if(r.s=='A'||r.s=='D'){
    if(u[i]<0||r.s=='D'){
     x=r.y;d=reflect(d,i,1);st.crossing++;stay=false;break;
    }
   }else if(r.s=='R'){
    assert(u[i]==0);
    if(d[i]%2){
     V v=plusv(d,C[i],-(d[i]+1)/2);
     assert(v[i]==-1);
     st.odd++;st.split+=r.count-1;
     for(int h=0;h<r.count;h++){
      int y=r.inv[h];assert(fold(y,v,J)==u);
      lowest(y,v,J,st,fn,reverse_order,depth+1);
     }
     return;
    }
   }else{
    assert(r.s=='N'||r.s=='K');
    if(u[i]<0){st.negative++;throw logic_error("negative imaginary");}
    if(r.s=='K'){st.compact_zero++;return;}
   }
  }
  if(stay){
   for(int i=0;i<8;i++)if(J>>i&1)assert(u[i]>=0&&xs[x].nb[i].s!='D');
   int h=dot(cor2[J],u);assert(h>=0&&h%2==0);st.end++;
   fn(Term{x,d,u,h/2});return;
  }
 }
 throw logic_error("no descent termination");
}
int down_to_closed(int x,int real,bool last){
 for(int k=0;k<128;k++){
  if(theta(x).h==one)return x;
  bool valid=false;
  for(int j=0;j<8;j++){
   int i=last?7-j:j;if(!(real>>i&1))continue;
   auto&e=xs[x].nb[i];
   if(e.s=='D'||e.s=='R'){
    x=e.s=='D'?e.y:e.inv[last?e.count-1:0];valid=true;break;
   }
  }
  assert(valid);
 }
 throw logic_error("fibre");
}
V highest(Region&L,const Term&t,bool alt=false){
 int x=t.x;auto&w=theta(x);int I0=w.real&L.J;
 assert(w.support==I0);
 V corrected=t.d;
 for(int i:L.simple)if(I0>>i&1){
  assert(t.d[i]%2==0);V k=scale(unit(i),t.d[i]/2);
  corrected=plusv(plusv(corrected,k,-1),w.act(k));
 }
 assert(w.act(corrected)==corrected&&plusv(t.d,w.act(t.d))==scale(corrected,2));
 auto it=L.shifts.try_emplace({x,alt},make_pair(0,V{}));
 if(it.second){
  int y=down_to_closed(x,I0,alt);
  assert(L.to_base.count(y));
  V s{},tt=plusv(cor2[L.J],xs[y].f,2);
  for(int k:pos[L.J]){
   auto&r=roots[k];
   if((r.supp&~I0)&&dot(r.a,tt)%4)s=plusv(s,r.a);
  }
  it.first->second={y,s};
 }
 auto &[y,shift]=it.first->second;
 return L.transport(plusv(corrected,shift),y);
}
}
