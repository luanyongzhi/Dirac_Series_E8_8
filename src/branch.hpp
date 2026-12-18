#pragma once
#include "character.hpp"
namespace e8{
V simple_coord(const V&d){
 static array<V,8> inv=[](){
  array<V,8>M{};
  for(int i=0;i<8;i++)for(int j=0;j<8;j++){
   int n=0;for(auto&r:roots)n+=r.b[i]*r.b[j];assert(n%30==0);M[i][j]=n/30;
  }
  for(int i=0;i<8;i++)for(int j=0;j<8;j++)assert(dot(C[i],M[j])==(i==j));
  return M;
 }();
 V t{};for(int i=0;i<8;i++)t[i]=dot(inv[i],d);
 return t;
}
bool nn(const V&u){for(int i:u)if(i<0)return false;return true;}
bool le(const V&a,const V&b){for(int j=0;j<8;j++)if(a[j]>b[j])return false;return true;}
V dyn(const V&b){V a{};for(int i=0;i<8;i++)if(b[i])a=plusv(a,C[i],b[i]);return a;}
struct RKey{
 int x,r;V u;
 bool operator==(const RKey&b)const{return x==b.x&&r==b.r&&u==b.u;}
};
struct RHash{
 size_t operator()(const RKey&k)const{
  U n=k.x*257U+k.r;
  for(int t:k.u)n=(n^unsigned(t))*1099511628211ULL;
  return n^(n>>32);
 }
};
struct Val{V d;I a;};
using Stage=unordered_map<RKey,Val,RHash>;
void contribute(Stage&q,const RKey&key,const V&d,I m){
 auto it=q.try_emplace(key,Val{d,m});if(!it.second)it.first->second.a+=m;
}
struct FInfo{int len;vector<pair<int,V>> v;};
struct Branch{
 int J;V T;int cut;bool cone; bool uncut=false;
 const vector<int> simple;
 using Bucket=pair<int,int>;
 unordered_map<int,vector<int>> fibres;
 map<pair<int,int>,FInfo> factors;
 unordered_map<int,int> lengths;
 map<Bucket,Stage> queue;
 I cols=0,starts=0,kept=0,mon=0,steps=0,forks=0,terms=0,below=0,peak=0;
 Branch(const Region&g,const V&t,int H,bool exact):J(g.J),T(t),cut(H),cone(exact),simple(g.simple){
  if(cone)assert(dot(t,cor2[J])==2*H);
 }
 int ell(int x){
  auto i=lengths.try_emplace(xs[x].k,0);if(i.second)i.first->second=len(x);
  return i.first->second;
 }
 bool keep(const V&u)const{
  // Full straightening never deletes a term. The final height is still checked.
  if(uncut)return true;
  if(cone)return nn(simple_coord(plusv(T,u,-1)));
  if(dot(cor2[J],u)>cut*2)return false;
  for(int i=J;;i=(i-1)&J){
   if(dot(plusv(cor2[J],cor2[i],-1),u)>cut*2)return false;
   if(!i)return true;
  }
 }
 const vector<int>&fibre(int z,int mask){
  if(fibres.count(z))return fibres.at(z);
  assert(theta(z).support==mask);
  auto reach=[&](bool down){
   vector<int> q{z};unordered_set<int>seen{z};
   auto put=[&](int y){if(seen.insert(y).second)q.push_back(y);};
   for(size_t i=0;i<q.size();i++){
    int x=q[i];
    if(i){
     assert(ell(x)<ell(z));
     V delta=simple_coord(plusv(theta(x).h,theta(z).h,-1));
     assert(nn(delta)&&delta!=V{});
    }
    for(int j:simple)if(mask>>j&1){
     auto&e=xs[x].nb[j];
     if(e.s=='D'||(!down&&(e.s=='A'||e.s=='N')))put(e.y);
     if(e.s=='R')for(int i=0;i<e.count;i++)put(e.inv[i]);
     if(!down&&e.s=='N')put(e.c);
    }
   }
   sort(q.begin(),q.end());return q;
  };
  auto a=reach(true);auto b=reach(false);assert(a==b);
  return fibres[z]=move(a);
 }
 const FInfo&idx(int x,int mask){
  auto it=factors.try_emplace({x,mask},FInfo{0,{}});
  auto&e=it.first->second;if(!it.second)return e;
  e.len=ell(x);auto&w=theta(x);V im=scale(xs[x].f,2);
  for(int i:pos[J])if(w.act(roots[i].a)==roots[i].a)im=plusv(im,roots[i].b);
  for(int i:pos[J])if(roots[i].supp&~mask){
   auto&r=roots[i];V y=w.act(r.a);
   int j=rootidx.at(pack(y));assert(roots[j].supp&~mask);
   if(i>j)continue;
   if(i==j){
    int k=dot(r.a,im);assert(k%2==0);
    if(k%4==0)continue;
   }
   e.v.push_back({i,plusv(r.b,roots[j].b)});
  }
  reverse(e.v.begin(),e.v.end());
  return e;
 }
 RKey rkey(int x,const V&d)const{return {x,theta(x).dmod.reduce(parity(d)),fold(x,d,J)};}
 void push(int x,const V&d,I a,const Bucket&prev,const V&before){
  auto k=rkey(x,d);
  // Test the direction of straightening before any cone cut.
  V inc=simple_coord(plusv(k.u,before,-1));
  assert(nn(inc)&&!(mask(inc)&~J));
  assert(!uncut||keep(k.u));if(!keep(k.u))return;
  Bucket b={dot(cor2[J],k.u),-ell(x)};assert(b>prev);
  contribute(queue[b],k,d,a);
 }
 Compact finish(){
  Compact ret;
  while(!queue.empty()){
   auto it=queue.begin();auto b=it->first;
   for(auto&[k,p]:it->second){
    I m=p.a;if(!m)continue;steps++;
    auto&d=p.d;int x=k.x;auto&u=k.u;
    bool end=true;
    for(int i:simple)if(u[i]<=0){
     auto&e=xs[x].nb[i];V a=reflect(d,i,1);
     if(e.s=='A'||e.s=='D'){
      if(!u[i]&&e.s=='A')continue;
      push(e.y,a,m,b,u);
     }else if(e.s=='R'){
      assert(u[i]==0);
      if(d[i]%2==0)continue;
      for(int j=0;j<e.count;j++)push(e.inv[j],plusv(d,C[i],-(d[i]+1)/2),m,b,u);
     }else if(e.s=='K'){
      if(u[i])push(x,a,-m,b,u);
     }else{
      assert(e.s=='N');
      if(!u[i])continue;
      push(e.y,a,-m,b,u);push(e.c,d,m,b,u);
      if(e.y==x){push(e.c,plusv(d,C[i]),m,b,u);forks++;}
     }
     end=false;break;
    }
    if(end){
     assert(b.first%2==0&&b.first<=2*cut);
     ret[key(Term{x,d,u,b.first/2})]+=m;
    }
   }
   queue.erase(it);
  }
  clean(ret);return ret;
 }
 Compact column(const K&k){
  auto[h,z,d]=k;int mask=theta(z).real&J;
  assert(theta(z).act(d)==d&&queue.empty());
  V lead=fold(z,d,J);assert(keep(lead));
  for(int x:fibre(z,mask)){
   starts++;assert(theta(x).act(d)==d);
   RKey u=rkey(x,d);assert(nn(simple_coord(plusv(u.u,lead,-1))));
   if(!keep(u.u))continue;
   kept++;
   auto&f=idx(x,mask);
   Stage p;
   contribute(p,u,d,(ell(z)-f.len)%2?-1:1);
   vector<Val> add;
   V diff=simple_coord(plusv(T,u.u,-1));
   for(auto&[i,delta]:f.v){
    assert(nn(delta)&&!(e8::mask(delta)&~J));
    if(cone&&!le(delta,diff))continue;
    V a=roots[i].a,beta=dyn(delta);add.clear();
    size_t count=p.size();peak=max(peak,I(count));
    for(auto&[j,v]:p)if(v.a&&keep(plusv(j.u,beta)))add.push_back({plusv(v.d,a),-v.a});
    for(auto&v:add)contribute(p,rkey(x,v.d),v.d,v.a);
   }
   for(auto&[j,v]:p)if(v.a){
    mon++;contribute(queue[{dot(cor2[J],j.u),-f.len}],j,v.d,v.a);
   }
  }
  auto r=finish();terms+=r.size();cols++;
  assert(r.at(k)==1&&r.begin()->first==k);
  for(auto&[t,a]:r)if(t!=k){
   auto[h0,x,e]=t;assert(h0>h);
   assert(nn(simple_coord(plusv(fold(x,e,J),lead,-1))));
  }
  return r;
 }
 string desc()const{
  ostringstream s;s<<"columns "<<cols<<" terms "<<terms<<" starts "<<starts<<" kept "<<kept<<" monomials "<<mon<<" steps "<<steps<<" forks "<<forks<<" peak "<<peak;
  return s.str();
 }
};
}
