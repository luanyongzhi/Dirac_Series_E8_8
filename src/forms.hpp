#pragma once
#include "bands.hpp"
namespace e8{
struct Packet{Standard u;I coeff;};
using Packets=unordered_map<int,Packet>;
void join(Packets&z,Standard u,I a){
 if(!a)return;
 auto it=z.try_emplace(u.label(),Packet{u,0});
 it.first->second.coeff+=a;
 if(!it.first->second.coeff)z.erase(it.first);
}
struct Work{
 I parents=0,walls=0,rows=0,cols=0,entries=0,nonint=0,small=0,solved=0;
 WallData stats;
 Stats low;
 int maxN=0;
 string brief()const{
  ostringstream t;t<<"parents "<<parents<<" points "<<stats.events<<" endpoints "<<stats.endpoint<<" walls "<<walls<<" nonint "<<nonint<<" maxd "<<stats.max_d<<" blocksheets "<<rows<<" maxn "<<maxN<<" cols "<<cols<<" solves "<<solved<<" entries "<<entries;
  return t.str();
 }
};
struct Buffer{
 unique_ptr<Graph> g;
 unique_ptr<KL> h;
 Buffer(int J,int x,const V&d){
  g=make_unique<Graph>(J,x,d);
  h=make_unique<KL>(*g,getenv("STRICT"),getenv("REVERSE"));
 }
};
struct Basis{
 int J;
 Facts facts;
 vector<unique_ptr<Buffer>> data;
 explicit Basis(int j,int b):J(j),facts(j){
  data.push_back(make_unique<Buffer>(J,b,V{}));
 }
 KL&integral(Standard p,const Gamma&g){
  assert(g.d==1);V d=plusv(p.l,g.n,-1);
  int name=Graph::label(p.x,d);
  for(auto&w:data)if(w->g->idx.count(name))return *w->h;
  data.push_back(make_unique<Buffer>(J,p.x,d));return *data.back()->h;
 }
};
struct Calculator{
 Basis&base;
 Work w;
 map<Gamma,Packets> queue;
 Compact sig;
 int H;
 int bound=INT_MAX;
 int lowerlevel=INT_MAX,proof_calls=0;
 bool retain(const Standard&s)const{
  if(bound==INT_MAX)return true;
  return absnorm(plusv(s.l,theta(s.x).act(s.l)))<=bound;
 }
 int mindepth(const Graph&g,const Gamma&gamma,int from){
  assert(gamma.d==1);
  for(int k=0;k<from;k++)for(int r:g.levels[k]){
   auto&w=theta(g.v[r].x);V t=plusv(gamma.n,w.act(gamma.n));
   if(absnorm(t)<=bound)return from-k;
  }
  return 0;
 }
 bool band=getenv("BANDS");
 bool canonical=getenv("CENTER");
 map<int,map<Chamber,Piece>> bands;
 int current=-1;
 I submitted=0,absorbed=0,newpos=0;
 explicit Calculator(Basis&B,int cut=INT_MAX):base(B),H(cut){}
 int height(const Standard&s)const{
  V u=plusv(s.l,theta(s.x).act(s.l));int J=base.J;
  for(int it=0;it<=120;it++){
   bool done=true;
   for(int j=0;j<8;j++)if((J>>j&1)&&u[j]<0){
    u=reflect(u,j);done=false;break;
   }
   if(done){
    int h=dot(cor2[J],u);
    assert(h>=0&&h%2==0);return h/2;
   }
  }
  throw logic_error("height");
 }
 void send(const Gamma&g,const Standard&s,I scale0){
  if(!scale0||!retain(s))return;
  if(!band){
   if(canonical&&g.d>120){
    Gamma cut=center(g);newpos++;
    assert(chamber(base.facts,s,cut).counts==chamber(base.facts,s,g).counts);
    expand_one(cut,s,scale0);
   }else expand_one(g,s,scale0);
   return;
  }
  if(H!=INT_MAX&&height(s)>H)return;
  Chamber c=chamber(base.facts,s,g);int k=absnorm(c.fixed);
  if(k<=current)throw logic_error("non-monotone discrete norm "+to_string(k)+" <= "+to_string(current));
  submitted++;
  auto&b=bands[k];auto p=b.try_emplace(move(c),Piece{s,g,scale0});
  if(!p.second){
   auto&r=p.first->second;
   absorbed++;
   if(g.d<r.g.d||(g.d==r.g.d&&g.n<r.g.n)){r.g=g;r.s=s;}
   r.a+=scale0;
  }
 }
 void expand_one(const Gamma&g,const Standard&s,I scale0){
  if(scale0==0)return;
  int h=height(s);
  if(h>H)return;
  w.parents++;
  lowest(s.x,plusv(s.l,one,-1),base.J,w.low,[&](const Term&t){
   assert(t.height==h);sig[key(t)]+=scale0;
  });
  points(base.facts,s,g,w.stats,[&](const Gamma&b,const Standard&v){
   assert(h==height(v));join(queue[b],v,scale0);
  });
 }
 using Pair=array<I,2>;
 static bool empty(const Pair&c){return !c[0]&&!c[1];}
 static void add(Pair&c,const Pair&a,I t){
  c[0]+=a[0]*t;c[1]+=a[1]*t;
 }
 void reflect_block(const Gamma&gamma,const Sys&sys,Packets&all,KL&kl,Packets&out){
  auto&g=kl.g;auto&v=g.v;
  w.walls++;w.nonint+=gamma.d>1;w.rows+=v.size();w.maxN=max(w.maxN,int(v.size()));
  auto label=[&](int i){
   auto&u=v[i];return Standard{u.x,gamma.d==1?plusv(gamma.n,u.d):u.d};
  };
  auto L=[&](int i){return pair<int,int>{v[i].m,i};};
  map<pair<int,int>,Pair> pending;
  unordered_map<int,Pair> result;
  for(auto it=all.begin();it!=all.end();){
   auto&p=it->second;auto&s=p.u;
   int code=gamma.d==1?Graph::label(s.x,plusv(s.l,gamma.n,-1)):s.label();
   auto pos=g.idx.find(code);
   if(pos==g.idx.end()){++it;continue;}
   int y=pos->second;
   assert(!(v[y].desc&sys.z)&&label(y).label()==s.label());
   int o=base.facts.orient(s,gamma);
   pending[L(y)][o&1]+=((o&2)?-1:1)*p.coeff;
   it=all.erase(it);
  }
  assert(pending.size());
  if(kl.width<128){
   int gap=mindepth(g,gamma,pending.rbegin()->first.first);
   if(gap>kl.width)throw logic_error("increase length window to "+to_string(gap)+" at "+gamma.show());
   proof_calls++;lowerlevel=min(lowerlevel,kl.width-gap);
  }
  I b0=kl.built;
  while(!pending.empty()){
   auto k=prev(pending.end());int y=k->first.second;
   Pair c=k->second;pending.erase(k);if(empty(c))continue;
   w.cols++;kl.solve(y);int diag=0;
   kl.expand(y,[&](int x,const Poly&p){
    int a=p.eval(-1);if(!a)return;
    if((v[y].m-v[x].m)%2)a=-a;
    descend(g,x,sys.z,[&](int i){
     if(i==y){diag+=a;return;}
     assert(v[i].m<v[y].m);
     if(!retain(label(i)))return;
     w.entries++;
     add(pending[L(i)],c,-a);
     if((v[y].m-v[i].m)%2)add(result[i],c,-2LL*a);
    });
   });
   assert(diag==1);
  }
  w.solved+=kl.built-b0;
  for(auto&[i,p]:result)if(!empty(p)){
   auto t=label(i);
   int o=base.facts.orient(t,gamma);
   assert(!p[1-(o&1)]);
   join(out,t,(o&2)?-p[o&1]:p[o&1]);
  }
 }
 void jump(const Gamma&gamma,Packets&all){
  if(all.empty())return;
  Sys sys;sys.create(gamma,base.J);
  Packets out;
  while(!all.empty()){
   auto p=all.begin()->second.u;
   if(gamma.d==1){
    auto&h=base.integral(p,gamma);reflect_block(gamma,sys,all,h,out);
   }else{
    if(!getenv("WHOLE")){
     Fragment block(base.J,gamma,sys);
     for(auto&[name,r]:all)block.seed(r.u);
     KL h(block.g,true,getenv("REVERSE"));
     int n=block.g.v.size();
     reflect_block(gamma,sys,all,h,out);
     w.rows+=int(block.g.v.size())-n;
     w.maxN=max(w.maxN,int(block.g.v.size()));
     assert(all.empty());continue;
    }
    Graph g(base.J);generate(g,gamma,sys,p);
    if(g.v.size()<=2)w.small++;
    KL h(g,getenv("STRICT"),getenv("REVERSE"));
    reflect_block(gamma,sys,all,h,out);
   }
  }
  for(auto&[i,r]:out)send(gamma,r.u,r.coeff);
 }
 void run(const Gamma&g,KL&kl,int y,const Column&start){
  assert(g.d==1);auto&v=kl.g.v;
  for(auto&[i,p]:start){
   I a=p.eval(-1);if(!a)continue;
   if((v[y].m-v[i].m)%2)a=-a;
   Standard s{v[i].x,plusv(g.n,v[i].d)};
   s.check(g);send(g,s,a);
  }
  bool log=getenv("DETAIL");
  if(log)cerr<<"initial "<<queue.size()<<" "<<w.brief()<<endl;
  int visits=0;
  while(band&&!bands.empty()){
   auto it=bands.begin();current=it->first;
   assert(queue.empty());
   for(auto&[c,r]:it->second)if(r.a){
    if(canonical&&r.g.d>120){
     Gamma cut=center(r.g);newpos++;
     assert(chamber(base.facts,r.s,cut).counts==c.counts);
     expand_one(cut,r.s,r.a);
    }else expand_one(r.g,r.s,r.a);
   }
   bands.erase(it);
   if(log)cerr<<"level "<<current<<" queue "<<queue.size()<<" pending "<<bands.size()<<" absorbed "<<absorbed<<" / "<<submitted<<" centres "<<newpos<<" "<<w.brief()<<endl;
   for(auto&[b,cs]:queue)jump(b,cs);
   queue.clear();
  }
  while(!queue.empty()){
   auto k=queue.begin();auto&b=k->first;auto&cs=k->second;
   if(log&&++visits%100==1)cerr<<"gamma "<<b.show()<<" "<<cs.size()<<" in "<<queue.size()<<" "<<w.brief()<<endl;
   // A representative of an open chamber can revisit a pending parameter.
   Packets batch;batch.swap(cs);Gamma value=b;
   queue.erase(k);jump(value,batch);
   assert(batch.empty());
  }
  clean(sig);
 }
};
// 4 times mu, including the central direction in an embedded Levi.
int phase4(const K&k,int J){
 auto[h,x,d]=k;auto&w=theta(x);
 V e=plusv(d,rho2[J]);return dot(plusv(e,w.act(e)),plusv(cor2[J],xs[x].f,2));
}
bool purity(const Compact&ord,const Compact&sig,int J){
 assert(ord.size());int q0=phase4(ord.begin()->first,J),eps=0;
 if(ord.size()!=sig.size())return false;
 for(auto&[k,a]:ord){
  auto j=sig.find(k);if(j==sig.end())return false;
  I b=j->second;int m=phase4(k,J)-q0;
  assert(m%4==0);if(m%8)b=-b;
  if(!eps)eps=a==b?1:-1;
  if(eps*a!=b)return false;
 }
 return true;
}
}
