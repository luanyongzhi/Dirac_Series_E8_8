import csv,gzip,sys,json
from pathlib import Path
assert __debug__
D=Path(__file__).resolve().parents[1]/'evidence'
def rows(n):
 with gzip.open(D/(n+'.csv.gz'),'rt')as f:yield from csv.DictReader(f)
def vector(s):return list(map(int,s[1:-1].split(',')))
def key(r):return int(r['x']),int(r['component']),sum(1<<j for j,v in enumerate(vector(r['IC']))if not v)
code="""<groups.at
<representations.at
<K_highest_weights.at
set G=E8_s
set b=KGB(G,0)
set check_low(int i,int y,vec l,vec n,vec ic)=void:
 let p=parameter(G,y,l/1,n/2) in
 assert(is_final(p) and not is_zero(p) and #x(p)=y and infinitesimal_character(p)=ic,"identity");
 prints("KL89|",i,"|",for k in LKTs(p) do highest_weight_one(k,b).mu od)
"""
m,n=map(int,sys.argv[1:3])
assert 0<=m<n<=130393
if len(sys.argv)==3:
 print(code)
 for i,r in enumerate(rows('full')):
  if m<=i<n:print(f"check_low({i},{r['x']},{vector(r['lambda'])},{vector(r['twice_nu'])},{vector(r['IC'])})")
 print('prints("KL89_END")\nquit')
else:
 want={(int(r['x']),int(r['component']),int(r['Z'])):sorted(json.loads(r['weights_E8'])) for r in rows('lowest')}
 got={};count=0
 for filename in sys.argv[3:]:
  end=0
  for s in open(filename,errors='replace'):
   assert not any(k in s.lower()for k in ['error:', 'evaluation aborted','bad_alloc','failure:'])
   if s.startswith('KL89|'):
    _,i,w=s.split('|');i=int(i)
    assert i not in got and not end
    got[i]=sorted(json.loads(w));count+=len(got[i])
   if s.strip()=='KL89_END':end+=1
  assert end==1
 for i,r in enumerate(rows('full')):
  if m<=i<n:
   a=want.pop(key(r));b=got.pop(i)
   assert a==b,(i,r,a,b)
 assert not got
 if n-m==130393:assert not want and count==265088
 print('PASS native LKTs',n-m,count)
