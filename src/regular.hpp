#pragma once
#include "inputs.hpp"
namespace e8{
int len(int x){
 auto&w=theta(x);V v=w.h;
 int n=0;
 for(int it=0;it<=120;it++){
  int k=min_element(v.begin(),v.end())-v.begin();
  if(v[k]>0){assert(v==one);break;}
  assert(v[k]<0&&it<120);v=reflect(v,k);n++;
 }
 int b=8;for(int j=0;j<8;j++)b-=w.mat[j][j];assert(b%2==0);
 n+=b/2;assert(n%2==0);return n/2;
}
struct Op{int t,b,c;};
struct Node{
 int x;V d;
 int m,desc=0,kill=0;
 array<Op,8> a;
};
struct Graph{
 int J;vector<int> simple;vector<Node> v;
 function<void(int)> fill,minimum;
 void ready(int i)const{if(fill)fill(i);}
 void pair_ready(int i,int j)const{
  if(!fill)return;
  ready(i);auto [t,b,c]=v[i].a[j];if(t==2||t==7)ready(c);
 }
 unordered_map<int,int> idx;
 vector<vector<int>> levels;
 static int label(int x,const V&d){return x*256+theta(x).dmod.reduce(parity(d));}
 int insert(int x,V d){
  auto u=idx.try_emplace(label(x,d),int(v.size()));
  if(u.second){
   assert(plusv(d,theta(x).act(d))==V{});
   v.push_back(Node{x,d,len(x),0,0,{}});
  }
  return u.first->second;
 }
 explicit Graph(int j):J(j){}
 Graph(int j,int x0,V d0):J(j){
  for(int i=0;i<8;i++)if(J>>i&1)simple.push_back(i);
  if(J==255){v.reserve(460000);idx.reserve(465000);}
  insert(x0,d0);
  for(int r=0;r<int(v.size());r++){
   int x=v[r].x;V d=v[r].d;
   for(int i:simple){
    auto&e=xs[x].nb[i];int b=r,t=-1,c=-1;
    if(e.s=='A'||e.s=='D'){
     b=insert(e.y,reflect(d,i));t=e.s=='D'?0:4;
    }else if(e.s=='N'){
     assert(!d[i]);b=insert(e.y,d);t=b==r?7:6;
     c=insert(e.c,d);
     int p=insert(e.c,plusv(d,C[i]));assert((p==c)==(t==6));
    }else if(e.s=='K'){assert(!d[i]);t=1;}
    else{
     assert(e.s=='R');
     if(d[i]%2)t=5;
     else{
      b=insert(x,plusv(d,C[i]));t=b==r?2:3;
      c=insert(e.inv[0],plusv(d,C[i],-d[i]/2));
      assert(e.count==4-t);
     }
    }
    v[r].a[i]={t,b,c};
    if(t<4)v[r].desc|=1<<i;
    if(t==5)v[r].kill|=1<<i;
   }
  }
  int offset=100;for(auto&r:v)offset=min(offset,r.m);
  for(int r=0;r<int(v.size());r++){
   auto&p=v[r];p.m-=offset;
   if(int(levels.size())<=p.m)levels.resize(p.m+1);
   levels[p.m].push_back(r);
  }
  for(int r=0;r<int(v.size());r++){
   auto&p=v[r];
   for(int i:simple){
    auto [t,b,c]=p.a[i];
    assert(v[b].a[i].b==r);
    assert(v[b].m-p.m==(t==4)-(t==0));
    if(c<0)continue;
    auto&w=v[c];assert(w.a[i].t==(t^4)&&w.m-p.m==(t>=4?1:-1));
    int q=w.a[i].c;assert(q==r||q==b);
    if(t==2||t==7)assert(w.a[i].b!=c&&v[w.a[i].b].a[i].c==r);
   }
  }
 }
 int get(const Input&p)const{int r=idx.at(p.x*256+p.c);assert(!(v[r].desc&p.z));return r;}
 template<class Fn>void action(int x,int j,Fn f)const{
  pair_ready(x,j);auto[t,b,c]=v[x].a[j];
  auto both=[&](int w){f(w,-1,0);f(w,1,1);};
  switch(t){
   case 0:f(x,1,1);f(b,1,1);return;
   case 1:f(x,1,0);f(x,1,1);return;
   case 2:both(x);both(c);both(v[c].a[j].b);return;
   case 3:f(x,1,1);f(b,-1,0);both(c);return;
   case 4:f(x,1,0);f(b,1,0);return;
   case 5:return;
   case 6:f(x,1,0);f(b,1,0);f(c,1,0);return;
   case 7:f(x,2,0);f(c,1,0);f(v[c].a[j].b,1,0);return;
   default:abort();
  }
 }
};
}
