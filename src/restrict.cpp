// Common interface for the full and Levi calculations. No Atlas library needed.
#include "compact.hpp"
int main(int argc,char**argv){
 assert(argc==2);
 loadgraph(argv[1]);
 unique_ptr<Basis> group;
 tuple<int,int,int> previous{-1,-1,-1};
 int row,x,J,b,w,extra,count=0;
 while(cin>>row>>x>>J>>b>>w>>extra){
  V l,n,g;
  for(auto p:{&l,&n,&g})for(int &v:*p)assert(cin>>v);
  auto p=byparam(x,l,n,g);
  assert(w ? J==(p.s|p.z) : J==255);
  assert(w>=0 && extra>=0);
  assert(b==base(x,J));
  Region &L=region(x,J);
  Stats st;
  if(!w){ // lowest types
   set<V> a;
   lowest(x,p.d(),J,st,[&](const Term&k){assert(a.insert(highest(L,k)).second);});
   cout<<row;
   for(auto &v:a)cout<<" "<<str(v);
   cout<<"\n";count++;continue;
  }
  auto key0=make_tuple(J,b,w);
  if(previous!=key0){
   group.reset();group=make_unique<Basis>(J,b);previous=key0;
  }
  Basis &B=*group;
  Gamma gam(g);
  auto&sol=B.integral({x,l},gam);auto&G=sol.g;
  int y=G.get(p);
  Calculator calc(B);
  calc.bound=min(absnorm(plusv(l,theta(x).act(l)))+extra,4*absnorm(g));
  if(w<128)assert(calc.mindepth(G,gam,G.v[y].m)<=w);
  for(auto &buf:B.data)buf->h->width=w;
  auto A=singular(sol,y,p.z);
  for(auto i=A.begin();i!=A.end();){
   auto&v=G.v[i->first];
   if(!calc.retain({v.x,plusv(g,v.d)}))i=A.erase(i);else ++i;
  }
  auto ord=restr(G,p.z,A,st);
  calc.run(gam,sol,y,A);
  auto &sig=calc.sig;assert(!ord.empty());
  auto first=ord.begin()->first;
  // Compute the sign on each lowest compact type itself, independently
  // of the atlas torus formula. h_b is in the ambient coroot lattice.
  V hb=plusv(rc,xs[b].f);
  for(int i:pos[J]){
   bool compact=find(L.compact.begin(),L.compact.end(),i)!=L.compact.end();
   assert((dot(roots[i].a,hb)%2==0)==compact);
  }
  auto parity_at=[&](const K&k){return dot(atType(L,k),hb);};
  int off=phase4(first,J),e0=parity_at(first);
  V center2=plusv(scale(one,2),rho2[J],-1);
  set<K> keys;for(auto &[k,a]:ord)keys.insert(k);for(auto &[k,a]:sig)keys.insert(k);
  I eps=0;bool found=false;
  ostringstream record;record<<row;
  for(auto&k:keys){
   int diff=phase4(k,J)-off;assert(diff%4==0);
   I r=ord.count(k)?ord.at(k):0,c=sig.count(k)?sig.at(k):0;
   int parity=parity_at(k)-e0;
   assert((diff-4*parity)%8==0);
   if(parity%2)c=-c;
   // Add the constant central shift before testing the ambient bound.
   V u=diffweight(J,k);
   assert(absnorm(plusv(u,center2))<=calc.bound);
   for(int j:L.simple)assert(u[j]>=0);
   if(eps && r==eps*c)continue;
   auto[h,z,t]=k;
   record<<" "<<h<<" "<<z<<" "<<str(t)<<" "<<r<<" "<<c;
   if(!eps){assert(k==first&&r==1&&abs(c)==1);eps=c;continue;}
   assert((r-eps*c)%2==0);
   int piv=0;I steps=0;
   // Earlier coefficients of the difference all vanish. Only the
   // ordinary multiplicity requires triangular elimination.
   I neg=(r-eps*c)/2,total=extract(ord,k,L,piv,steps);
   assert(neg>0&&total>=neg);
   cout<<record.str()<<" "<<str(atType(L,first))<<" "<<str(atType(L,k))
       <<" "<<total-neg<<" "<<neg<<endl;
   found=true;break;
  }
  assert(found);count++;
 }
 assert(cin.eof()&&count);
 cout<<"END "<<count<<endl;
}
