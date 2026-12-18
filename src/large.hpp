// Optional store for the top columns of the principal E8 block.
// Keys are offsets in 32-byte cells. Hash collisions are resolved by full comparison.
// Included inside namespace e8, after struct Poly.
struct Pool{
 using Stamp=uint32_t;
 struct Shard{
  struct Record{Stamp hash;unsigned id;};
  vector<Record> list;
  unsigned n=0;
  void extend(){
   vector<Record> tmp(list.size()?2*list.size():16);
   for(auto&e:list)if(e.id){
    unsigned k=e.hash&(tmp.size()-1);
    while(tmp[k].id)k=(k+1)&(tmp.size()-1);
    tmp[k]=e;
   }
   tmp.swap(list);
  }
 };
 struct Size{
  size_t count=0;
  size_t size()const{return count;}
 }where;
 vector<Shard> shards;
 using Half=uint16_t;
 vector<unique_ptr<Half[]>> pages;
 static constexpr size_t SIZE=1<<19;
 size_t pos=2;
 int largest=0;
 Pool():shards(4096){
  static_assert(sizeof(int)==4&&sizeof(Half)==2);
  pages.emplace_back(new Half[SIZE*16]);
  Half*a=ptr(1);a[0]=a[1]=1;
 }
 Half*ptr(unsigned k)const{return pages[k/SIZE].get()+(k%SIZE)*16;}
 static int id(unsigned k){int t;memcpy(&t,&k,sizeof(t));return t;}
 static unsigned ref(int i){unsigned k;memcpy(&k,&i,sizeof(k));return k;}
 static bool same(const Half*a,const Poly&p){
  if((a[0]&255)!=p.n)return false;
  if(a[0]>255)return memcmp(a+1,p.a,p.n*sizeof(int))==0;
  for(int j=0;j<p.n;j++)if(a[1+j]!=p.a[j])return false;
  return true;
 }
 int intern(const Poly&p){
  assert(p.n&&p.pos());
  if(p.n==1&&p.a[0]==1)return 1;
  U h=p.key();
  h=(h^(h>>30))*0xbf58476d1ce4e5b9ULL;
  h=(h^(h>>27))*0x94d049bb133111ebULL;
  h^=h>>31;
  auto&t=shards[h%shards.size()];
  Stamp hash=h>>24;
  if(3*t.n>=2*t.list.size())t.extend();
  unsigned j=hash&(t.list.size()-1);
  while(t.list[j].id){
   if(t.list[j].hash==hash&&same(ptr(t.list[j].id),p))return id(t.list[j].id);
   j=(j+1)&(t.list.size()-1);
  }
  int m=*max_element(p.a,p.a+p.n);largest=max(largest,m);
  bool full=m>65535;
  size_t cells=1+(p.n*(full?2:1))/16;
  if((pos%SIZE)+cells>SIZE)pos+=SIZE-pos%SIZE;
  assert(pos<UINT_MAX&&pos/SIZE<=pages.size());
  if(pos/SIZE==pages.size())pages.emplace_back(new Half[SIZE*16]);
  Half*a=ptr(pos);
  a[0]=p.n+(full?256:0);
  if(full)memcpy(a+1,p.a,p.n*sizeof(int));
  else for(int k=0;k<p.n;k++)a[k+1]=p.a[k];
  unsigned r=pos;pos+=cells;
  t.list[j]={hash,r};++t.n;++where.count;
  assert(same(a,p));
  return id(r);
 }
 Poly get(int k)const{
  assert(k);
  auto*a=ptr(ref(k));Poly p;p.n=a[0]&255;
  assert(p.n>0&&p.n<=35);
  if(a[0]>255)memcpy(p.a,a+1,p.n*sizeof(int));
  else for(int j=0;j<p.n;j++)p.a[j]=a[j+1];
  return p;
 }
};
