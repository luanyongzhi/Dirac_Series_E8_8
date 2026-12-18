#include "forms.hpp"
#include "branch.hpp"
// Classification-only entry for the restricted forms and their compact witnesses.
using namespace e8;
V atType(Region&L,const K&k){
 auto[h,x,t]=k;
 assert(theta(x).act(t)==t);
 V u=fold(x,t,L.J);assert(dot(cor2[L.J],u)==2*h);
 Term w{x,t,u,h};assert(key(w)==k);
 Stats st;
 lowest(x,t,L.J,st,[&](const Term&a){assert(key(a)==k);});
 assert(st.end==1&&st.odd==0&&st.crossing==0);
 V v=highest(L,w);assert(highest(L,w,true)==v);
 return v;
}
V diffweight(int J,const K& k){
 auto[h,x,d]=k;return fold(x,d,J);
}
I extract(const Compact&ord,const K&target,Region&L,int &npiv,I &steps){
 int J=L.J;V T=diffweight(J,target);
 int H=get<0>(target);Branch op(L,T,H,true);
 Compact kept;
 for(auto&[k,t]:ord)if(op.keep(diffweight(J,k)))kept[k]=t;
 I m=0;bool track=getenv("PIVOTS");
 while(!kept.empty()){
  auto[k,u]=*kept.begin();assert(u>0);npiv++;
  auto[h,x,d]=k;assert(h<=H);
  if(track)cerr<<"pivot "<<npiv<<" "<<h<<"/"<<H<<" x "<<x<<" t "<<str(d)<<" size "<<kept.size()<<endl;
  if(h==H){
   assert(T==diffweight(J,k));
   if(k==target){assert(!m);m=u;}
   kept.erase(kept.begin());continue;
  }
  Compact a=op.column(k);
  for(auto&[j,v]:a)if(!(kept[j]-=u*v))kept.erase(j);
 }
 steps+=op.steps;
 return m;
}
