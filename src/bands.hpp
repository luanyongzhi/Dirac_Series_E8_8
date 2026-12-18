#pragma once
#include "wall.hpp"
namespace e8{
// Work on the open side immediately before a reducibility point.
// Do not identify endpoint values with these limiting values.
inline int absnorm(const V&v){
 static array<V,8> inv=[](){
  array<V,8>T{};
  for(int i=0;i<8;i++)for(int j=0;j<8;j++){
   int q=0;for(auto&r:roots)q+=r.b[i]*r.b[j];assert(q%30==0);T[i][j]=q/30;
  }
  for(int i=0;i<8;i++)for(int j=0;j<8;j++)assert(dot(C[i],T[j])==(i==j));
  return T;
 }();
 int q=0;for(int i=0;i<8;i++)q+=v[i]*dot(v,inv[i]);return q;
}
Gamma center(const Gamma&g){
 // Reflect to the fundamental affine alcove. Return the centre of its open face.
 vector<int> word;
 auto&r=roots.back();assert(dot(r.b,one)==29);
 V a=g.n;
 int limit=1;for(auto&b:roots)limit+=1+abs(dot(g.n,b.b))/g.d;
 for(int step=0;step<limit;step++){
  int i=min_element(a.begin(),a.end())-a.begin();
  if(a[i]<0){word.push_back(i);a=reflect(a,i);continue;}
  int m=dot(a,r.b)-g.d;
  if(m<=0)break;
  a=plusv(a,r.a,-m);word.push_back(8);
 }
 assert(*min_element(a.begin(),a.end())>=0&&dot(a,r.b)<=g.d);
 int n=(dot(a,r.b)<g.d),d=1;
 for(int i=0;i<8;i++)if(a[i]){n++;d=lcm(d,r.b[i]);}
 assert(n&&n*d<=540);
 for(int i=0;i<8;i++)if(a[i])a[i]=d/r.b[i];
 d*=n;
 for(auto i=word.rbegin();i!=word.rend();i++){
  if(*i<8)a=reflect(a,*i);
  else a=plusv(a,r.a,d-dot(a,r.b));
 }
 Gamma s(a,d);
 for(auto&r0:roots){
  int u=dot(g.n,r0.b),v=dot(s.n,r0.b);
  assert((u%g.d==0)==(v%s.d==0));
  assert(u/g.d-(u%g.d<0)==v/s.d-(v%s.d<0));
 }
 return s;
}
struct Chamber{
 int code;V fixed;string counts;
 bool operator<(const Chamber&b)const{return tie(code,fixed,counts)<tie(b.code,b.fixed,b.counts);}
};
Chamber chamber(Facts&root,const Standard&s,const Gamma&g){
 auto&f=root.of(s.x);auto&w=theta(s.x);s.check(g);
 V a=plusv(s.l,w.act(s.l));
 V u=plusv(scale(g.n,2),a,-g.d);
 string key;
 auto keep=[&](int j,int v){
  // Number of positive candidates j,j+2,... STRICTLY before the endpoint.
  int k=v<=g.d*j?0:1+(v-g.d*j-1)/(2*g.d);
  assert(k<256);key+=char(k);
 };
 for(int k:f.real){
  auto&b=roots[k].b;int v=dot(b,g.n);assert(v>=0);
  int r=dot(b,f.rr2);assert(r%2==0);
  int p=dot(b,s.l)+r/2;assert(v||!(p&1));
  keep(1+(p&1),v);
 }
 for(int k:f.cd){
  auto&b=roots[k].b;int v=dot(b,u);assert(v>=abs(dot(a,b))*g.d);
  keep(abs(dot(a,b))+2,v);
 }
 return {s.label(),a,move(key)};
}
struct Piece{Standard s;Gamma g;I a;};
}
