#pragma once
#include "poly.hpp"
namespace e8{
void KL::separate(int y,int other){
 auto&v=g.v;int m=v[y].m;
 using Row=unordered_map<int,Poly>;
 Row cap,p;
 vector<vector<int>> rows(m);
 for(int x:active)if(buf[x].n){
  g.ready(x);for(int j:g.simple)g.pair_ready(x,j);
  assert(buf[x].pos());cap[x]=buf[x];
  if(x!=y&&x!=other){assert(v[x].m<m);rows[v[x].m].push_back(x);}
 }
 clear();
 Poly onep{};onep.put(0,1);
 assert(cap.at(y)==onep&&cap.at(other)==onep);
 p[y]=onep;p[other]={};
 auto get=[&](int i){
  if(!cap.count(i))return Poly{};
  assert(p.count(i));return p.at(i);
 };
 auto put=[&](int i,const Poly&a){
  assert(a.pos());
  Poly t=cap.at(i);t.add(a,-1);assert(t.pos());
  if(!p.try_emplace(i,a).second)assert(p.at(i)==a);
 };
 map<int,Row> rhs;
 for(int j:g.simple)if(v[y].kill>>j&1)rhs[j]={};
 for(int l=m-1;l>=0;l--){
  int d=m-l;
  for(int x:rows[l]){
   for(int j:g.simple){
    if(!(v[y].desc>>j&1))continue;
    auto[t,b,c]=v[x].a[j];
    if(t==5)put(x,{});
    if(t==4)put(x,get(b));
    if(t==6)put(x,get(c));
    if(t==7){Poly a=get(c);a.add(get(v[c].a[j].b));put(x,a);}
    if(p.count(x))break;
   }
  }
  while(true){
   int before=p.size();int bad=-1;
   for(int x:rows[l])if(!p.count(x)){
    for(auto&[j,R]:rhs){
     auto[t,b,c]=v[x].a[j];
     if(t==1){
      Poly r=R[x],a{};
      for(int i=0;i<(d+1)/2;i++)a.put(i,r.at(i)-a.at(i-1));
      put(x,a);
     }else if(t==4||t==6||t==7){
      int u=t==4?b:c;Poly z=R[u];z.add(get(u),-1,1);
      if(t==4)put(x,z);
      if(t==7){z.add(get(v[c].a[j].b));put(x,z);}
      if(t==6){
       z.add(get(u));
       if(!cap.count(b)||p.count(b)){z.add(get(b),-1);put(x,z);}
       else{
        Poly s=cap.at(x);s.add(cap.at(b));
        if(!z.n)put(x,{});
        else if(s==z)put(x,cap.at(x));
       }
      }
     }
     if(p.count(x))break;
    }
    if(!p.count(x))bad=x;
   }
   if(bad<0)break;
   if(before==int(p.size())){
    cerr<<"unseparated "<<y<<" "<<other<<" m="<<m<<" row "<<bad<<" L="<<l<<" cap="<<cap[bad].show()<<"\n";
    for(int j:g.simple)cerr<<j<<" "<<v[y].a[j].t<<" "<<v[other].a[j].t<<" "<<v[bad].a[j].t<<"\n";
    throw logic_error("ambiguous pair");
   }
  }
  if(d%2)for(int x:rows[l]){
   int a=get(x).at(d/2);if(!a)continue;
   for(auto&[j,R]:rhs)if(v[x].desc>>j&1){
    solve(x);
    expand(x,[&](int i,const Poly&b){R[i].add(b,a,(d+1)/2);});
   }
  }
 }
 for(int j:g.simple)if((v[y].desc|v[y].kill)>>j&1){
  Row r;
  for(auto&[i,h]:p)if(h.n){
   g.action(i,j,[&](int x,int a,int k){r[x].add(h,a,k);});
   if(v[y].desc>>j&1){r[i].add(h,-1);r[i].add(h,-1,1);}
  }
  if(rhs.count(j))for(auto&[i,h]:rhs[j])r[i].add(h,-1);
  for(auto&[i,h]:r)if(v[i].m>m-width)assert(!h.n);
 }
 assert(p.size()==cap.size()&&active.empty());
 for(auto&[i,h]:p)if(h.n)acc(i)=h;
 save(y,true);clear();
 for(auto&[i,h]:cap){h.add(get(i),-1);if(h.n)acc(i)=h;}
 save(other,true);clear();
}
}
