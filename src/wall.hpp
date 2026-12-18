#pragma once
#include "character.hpp"
namespace e8{
struct Gamma{
 V n;int d; I norm;
 Gamma(V a,int b=1):n(a),d(b),norm(0){
  assert(b>0);int g=b;for(int i:a)g=gcd(g,i);
  d/=g;for(int&i:n)i/=g;
  __int128 sum=0;
  for(auto&r:roots){I x=dot(r.b,n);sum+=__int128(x)*x;}
  assert(sum>=0 && sum%30==0 && sum/30<=numeric_limits<I>::max());
  norm=I(sum/30);
 }
 bool operator<(const Gamma&b)const{
  __int128 a1=__int128(norm)*b.d*b.d,a2=__int128(b.norm)*d*d;
  if(a1!=a2)return a1>a2;
  return tie(n,d)<tie(b.n,b.d);
 }
 string show()const{return str(n)+"/"+to_string(d);}
};
struct Standard{
 int x;V l; // actual Levi lambda + rho_G - rho_J
 int label()const{return Graph::label(x,l);}
 void check(const Gamma&g)const{
  V a=plusv(scale(l,g.d),g.n,-1);
  assert(plusv(a,theta(x).act(a))==V{});
 }
};
struct Sys{
 vector<int> simple;
 vector<int> word[8];int last[8];
 int J,z=0;
 void create(const Gamma&g,int j){
  J=j;
  if(g.d==1){
   for(int i=0;i<8;i++)if(J>>i&1){assert(g.n[i]>=0);if(!g.n[i])z|=1<<i;simple.push_back(i);}
   return;
  }
  vector<int> beta;
  for(int k:pos[J])if(dot(roots[k].b,g.n)%g.d==0){
   int u=dot(roots[k].b,g.n);assert(u>=0);
   bool is=true;
   for(int a:beta)if(dot(roots[a].a,roots[k].b)==1){is=false;break;}
   beta.push_back(k);
   if(!is)continue;
   int r=simple.size();assert(r<8);if(!u)z|=1<<r;
   simple.push_back(k);V a=roots[k].a;
   for(int c=0;c<31;c++){
    int p=max_element(a.begin(),a.end())-a.begin();
    if(a[p]==2){assert(a==C[p]);last[r]=p;break;}
    assert((J>>p&1)&&a[p]==1);word[r].push_back(p);
    a=reflect(a,p);
   }
   assert(a==C[last[r]]);
  }
  for(int i:simple)for(int h:simple)if(i!=h)assert(dot(roots[i].a,roots[h].b)<=0);
 }
};
void move_along(Standard&u,int i){
 auto&e=xs[u.x].nb[i];u.l=reflect(u.l,i,-int(e.s=='R'));u.x=e.y;
}
template<class Fn>void neighbors(Graph&g,const Gamma&gamma,const Sys&sys,int r,Fn&enter){
  Standard p{g.v[r].x,g.v[r].d};int m=g.v[r].m;
  for(int j:g.simple){
   auto&beta=roots[sys.simple[j]];
   Standard q=p;auto&path=sys.word[j];
   for(int i:path)move_along(q,i);
   auto put=[&](int x,const V&v,int add){
    Standard s{x,v};for(auto it=path.rbegin();it!=path.rend();++it)move_along(s,*it);
    return enter(s,m+add);
   };
   int i=sys.last[j],a=dot(gamma.n,beta.b)/gamma.d;
   int t,b=r,c=-1;auto&e=xs[q.x].nb[i];int k=q.l[i]-a;
   if(e.s=='D'||e.s=='A'){
    int s=dot(theta(p.x).h,beta.b);assert(s);t=s<0?0:4;
    b=put(e.y,plusv(q.l,C[i],-k),s<0?-1:1);
   }else if(e.s=='K'){assert(!k);t=1;}
   else if(e.s=='N'){
    assert(k==0);b=put(e.y,q.l,0);t=b==r?7:6;
    c=put(e.c,q.l,1);
    int other=put(e.c,plusv(q.l,C[i]),1);assert((c==other)==(t==6));
   }else{
    assert(e.s=='R');
    if(k%2)t=5;
    else{
     b=put(q.x,plusv(q.l,C[i]),0);t=b==r?2:3;
     c=put(e.inv[0],plusv(q.l,C[i],-k/2),-1);
     int other=put(e.inv[1],plusv(q.l,C[i],-k/2),-1);
     assert(e.count==4-t&&((c==other)==(t==3)));
    }
   }
   g.v[r].a[j]={t,b,c};
   if(t<4)g.v[r].desc|=1<<j;
   if(t==5)g.v[r].kill|=1<<j;
  }
}
struct Fragment{
 Graph g;
 const Gamma&gamma;
 const Sys&sys;
 vector<char> ready;
 vector<int> rs;
 Fragment(int J,const Gamma&ga,const Sys&sy):g(J),gamma(ga),sys(sy){
  for(int j=0;j<int(sys.simple.size());j++)g.simple.push_back(j);
  for(int k:pos[J])if(!(dot(gamma.n,roots[k].b)%gamma.d))rs.push_back(k);
  g.fill=[this](int x){complete(x);};
  g.minimum=[this](int x){
   // Every inverted integral positive root must be real and nonparity.
   // The imaginary roots may be compact.
   const auto&n=g.v[x];auto&w=theta(n.x);
   V R2{};
   for(int k:rs)if(dot(w.h,roots[k].b)<0)assert(plusv(w.act(roots[k].a),roots[k].a)==V{});
   for(int k:pos[g.J])if(dot(w.h,roots[k].b)<0&&plusv(w.act(roots[k].a),roots[k].a)==V{})R2=plusv(R2,roots[k].a);
   for(int k:rs)if(dot(w.h,roots[k].b)<0){
    auto&b=roots[k].b;int number=2*(dot(gamma.n,b)/gamma.d-dot(n.d,b))+dot(R2,b);
    assert(number%4==0);
   }
  };
 }
 int level(int x){
  auto&w=theta(x);int h=8;
  for(int j=0;j<8;j++)h-=w.mat[j][j];
  assert(h%2==0);h/=2;
  for(int k:rs)h+=dot(w.h,roots[k].b)<0;
  return h/2;
 }
 int add(Standard s,int h){
  auto i=g.idx.try_emplace(s.label(),int(g.v.size()));
  if(i.second){
   s.check(gamma);assert(h==level(s.x));
   g.v.push_back({s.x,s.l,h,0,0,{}});ready.push_back(false);
  }
  int y=i.first->second;assert(g.v[y].m==h);return y;
 }
 void complete(int r){
  if(ready[r])return;
  ready[r]=true;
  auto insert=[&](Standard s,int h){return add(s,h);};
  neighbors(g,gamma,sys,r,insert);
 }
 void seed(Standard s){int i=add(s,level(s.x));complete(i);}
};
void generate(Graph&g,const Gamma&gamma,const Sys&sys,Standard start){
 assert(gamma.d>1&&g.v.empty());int l=sys.simple.size();
 for(int j=0;j<l;j++)g.simple.push_back(j);
 auto enter=[&](Standard s,int h){
  int k=g.idx.size();
  auto it=g.idx.try_emplace(s.label(),k);
  if(it.second){
   s.check(gamma);g.v.push_back({s.x,s.l,h,0,0,{}});
  }
  int w=it.first->second;
  assert(g.v[w].m==h);return w;
 };
 enter(start,0);
 int offset=0;
 for(int r=0;r<int(g.v.size());r++){
  int m=g.v[r].m;
  offset=min(offset,m);
  neighbors(g,gamma,sys,r,enter);
 }
 for(int x=0;x<int(g.v.size());x++){
  auto&p=g.v[x];p.m-=offset;
  if(int(g.levels.size())<=p.m)g.levels.resize(p.m+1);
  g.levels[p.m].push_back(x);
  for(int j:g.simple){
   auto[t,b,c]=p.a[j];assert(g.v[b].a[j].b==x);
   if(c<0)continue;
   auto&w=g.v[c];assert(w.a[j].t==(t^4));
   int k=w.a[j].c;assert(k==b||k==x);
   if(t==2||t==7)assert(w.a[j].b!=c&&g.v[w.a[j].b].a[j].c==x);
  }
 }
}
struct Info{
 vector<int> real,cd;
 V rr2{};
 Info(int x,int J){
  auto&w=theta(x);
  for(int i:pos[J]){
   auto&r=roots[i];if(dot(w.h,r.b)>0)continue;
   V z=w.act(r.a);
   if(plusv(r.a,z)==V{}){
    rr2=plusv(rr2,r.a);real.push_back(i);
   }else cd.push_back(i);
  }
  assert(cd.size()%2==0);
 }
};
struct Facts{
 int J;
 unordered_map<int,Info> info;
 explicit Facts(int j):J(j){}
 const Info&of(int x){return info.try_emplace(xs[x].k,x,J).first->second;}
 int orient(const Standard&s,const Gamma&g){
  if(g.d==1)return 0;
  auto&I0=of(s.x);int n=0;
  for(int k:I0.cd)if(dot(roots[k].b,g.n)%g.d)n++;
  assert(n%2==0);n/=2;
  for(int k:I0.real){
   auto&b=roots[k].b;
   int v=dot(b,g.n);assert(v>=0);
   if(!(v%g.d))continue;
   int a=dot(b,I0.rr2);assert(!(a%2));
   if(!((v/g.d-dot(b,s.l)+a/2)%2))n++;
  }
  return n;
 }
};
struct WallData{
 I roots=0,steps=0,zero=0,events=0,endpoint=0;
 int max_d=0;
};
template<class Fn>void points(Facts&root,const Standard&s,const Gamma&g,WallData&cnt,Fn fn){
 auto&f=root.of(s.x);auto&w=theta(s.x);s.check(g);
 V a=plusv(s.l,w.act(s.l));
 V u=plusv(scale(g.n,2),a,-g.d);
 vector<pair<int,int>> q;
 bool end=false;
 auto push=[&](int k,int t){ // normalized 0 < r = k*d/t <=1
  int b=g.d*k;
  if(b==t){end=true;return;}
  assert(t>b&&b>0);int h=gcd(b,t);
  q.emplace_back(b/h,t/h);
 };
 for(int k:f.real){
  auto&b=roots[k].b;
  int v=dot(b,g.n);assert(v>=0);
  int r=dot(b,f.rr2);assert(r%2==0);
  int p=dot(b,s.l)+r/2;
  for(int m=1+(p&1);m*g.d<=v;m+=2)push(m,v);
 }
 for(int k:f.cd){
  auto&b=roots[k].b;int b0=dot(b,g.n);assert(b0>=0);
  int v=dot(b,u),A=abs(dot(a,b));
  assert(v>=0);
  for(int m=A+2;m*g.d<=v;m+=2)push(m,v);
 }
 cnt.endpoint+=end;cnt.roots+=q.size();
 sort(q.begin(),q.end());q.erase(unique(q.begin(),q.end()),q.end());
 for(auto[r,b]:q){
  // eta+r*nu. Use long long temporaries and reduce before storing.
  array<I,8> tmp{};I den=2LL*g.d*b,common=den;
  for(int i=0;i<8;i++){tmp[i]=I(g.d)*b*a[i]+I(r)*u[i];common=gcd(common,tmp[i]);}
  assert(den/common<INT_MAX);
  V t{};for(int i=0;i<8;i++){assert(abs(tmp[i]/common)<INT_MAX);t[i]=int(tmp[i]/common);}
  Standard v=s;
  for(int h=0;h<190;h++){
   bool done=true;
   for(int i=0;i<8;i++)if(root.J>>i&1){
    auto&e=xs[v.x].nb[i];
    if((e.s=='D'||e.s=='A')&&(t[i]<0||(!t[i]&&e.s=='D'))){
     cnt.steps++;cnt.zero+=!t[i];
     v.x=e.y;v.l=reflect(v.l,i);t=reflect(t,i);
     done=false;break;
    }
   }
   if(done)break;
   assert(h<189);
  }
  for(int i=0;i<8;i++)if(root.J>>i&1)assert(t[i]>=0);
  Gamma p(t,int(den/common));cnt.max_d=max(cnt.max_d,p.d);cnt.events++;
  v.check(p);
  assert(__int128(p.norm)*g.d*g.d<__int128(g.norm)*p.d*p.d);
  fn(p,v);
 }
}
}
