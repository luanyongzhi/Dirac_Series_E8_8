#pragma once
#include "core.hpp"
namespace e8{
V bits(int u){V a{};for(int j=0;j<8;j++)a[j]=u>>j&1;return a;}
struct Input{
 int x,c,s,z,bl,r;
 V lam,nu;
 V g()const{return bits(255-z);}
 U id()const{return (U(x)<<16)|(c<<8)|z;}
 V d()const{return plusv(lam,one,-1);}
 void check()const{
  auto&w=theta(x);
  V a=plusv(lam,g(),-1);
  assert(w.support==s&&plusv(a,w.act(a))==V{});
  assert(nu==plusv(g(),w.act(g()),-1)&&w.dmod.reduce(parity(a))==c);
  for(int i=0;i<8;i++)if(z>>i&1)for(int j=0;j<i;j++)if(z>>j&1)assert(!C[i][j]);
 }
};
V rat2(const vector<int>&a,int k){
 V v=scale(take(a,k),2);
 int d=a.at(k+8);assert(d>0);for(int&t:v){assert(t%d==0);t/=d;}return v;
}
Input byparam(int x,const V&lam,const V&nu,const V&g,int bl=-1,int r=-1){
 auto&w=theta(x);int c=w.dmod.reduce(parity(plusv(lam,g,-1)));
 assert(g==bits(mask(g)));
 Input a{x,c,w.support,255-mask(g),bl,r,lam,nu};
 a.check();return a;
}
map<pair<int,int>,int> base_map;
int base(int x,int J){
 int c=down_to_closed(x,J,false);
 if(!base_map.count({J,c})){
  Region tmp(J,c);
  for(auto &[i,r]:tmp.to_base)base_map[{J,i}]=tmp.to_base.begin()->first;
 }
 int b=base_map.at({J,c});
 int d=down_to_closed(x,J,true);
 assert(base_map.at({J,d})==b);
 return b;
}
map<pair<int,int>,Region> regions;
Region& region(int x,int J){
 int b=base(x,J);
 return regions.try_emplace({J,b},J,b).first->second;
}
}
