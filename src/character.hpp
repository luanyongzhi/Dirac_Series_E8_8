#pragma once
#include "separate.hpp"
namespace e8{
using K=tuple<int,int,V>;
using Compact=map<K,I>;
using Column=unordered_map<int,Poly>;
template<class F>void descend(const Graph&g,int i,int z,const F&fn,bool reverse=false){
 g.ready(i);auto&u=g.v[i];
 if(!(u.desc&z)){fn(i);return;}
 int j=reverse?31-__builtin_clz(unsigned(u.desc&z)):__builtin_ctz(u.desc&z);
 auto [t,b,c]=u.a[j];assert(t<4);g.pair_ready(i,j);
 if(t==1)return;
 descend(g,t?c:b,z,fn,reverse);
 if(t==2)descend(g,g.v[c].a[j].b,z,fn,reverse);
}
Column singular(KL&h,int y,int z,bool reverse=false){
 auto&g=h.g;assert(!(g.v[y].desc&z));
 h.solve(y);
 Column out;
 h.expand(y,[&](int x,const Poly&p){
  int sign=(g.v[y].m-g.v[x].m)%2?-1:1;
  descend(g,x,z,[&](int k){out[k].add(p,sign);},reverse);
 });
 for(auto i=out.begin();i!=out.end();)if(!i->second.n)i=out.erase(i);else ++i;
 assert(out.at(y).n==1&&out.at(y).at(0)==1);
 return out;
}
K key(const Term&t){
 auto&w=theta(t.x);V v=half(plusv(t.d,w.act(t.d)));
 assert(w.dmod.reduce(parity(t.d))==w.dmod.reduce(parity(v)));
 return {t.height,t.x,v};
}
template<class T>void clean(map<T,I>&r){
 for(auto j=r.begin();j!=r.end();)if(!j->second)j=r.erase(j);else ++j;
}
Compact restr(const Graph&g,int z,const Column&a,Stats&s,int H=INT_MAX){
 Compact w;V zz=bits(z);
 for(auto&[i,p]:a){
  int m=p.eval();if(!m)continue;
  auto&n=g.v[i];V d=plusv(n.d,zz,-1);
  lowest(n.x,d,g.J,s,[&](const Term&t){if(t.height<=H)w[key(t)]+=m;});
 }
 clean(w);return w;
}
void diff(const Compact&got,const Compact&exp){
 if(got==exp)return;
 cerr<<"sizes "<<got.size()<<" vs "<<exp.size()<<endl;
 Compact r=got;for(auto&[k,t]:exp)r[k]-=t;
 clean(r);cerr<<"differences "<<r.size()<<endl;int n=4;
 for(auto&[k,t]:r){auto[h,x,d]=k;cerr<<h<<" "<<x<<" "<<str(d)<<" gap="<<t<<endl;if(!--n)break;}
 throw logic_error("compact discrepancy");
}
}
