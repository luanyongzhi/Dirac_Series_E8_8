"""Compact types in the equal-rank Levi, in doubled coordinates."""
from pathlib import Path
R=Path(__file__).resolve().parent.parent/"evidence"
def load(f):return json.loads(f.read_bytes())
import gzip,sys,json,re,collections,itertools
from fractions import Fraction
from functools import lru_cache

if not __debug__:raise RuntimeError('assertions required')

e=range(8)
def idx(t):return [i for i in e if t>>i&1]
def bits(xs):return sum(1<<i for i in xs)
def sub(a,b):return tuple(i-j for i,j in zip(a,b))
def add(a,b):return tuple(i+j for i,j in zip(a,b))
def dot(a,b):return sum(i*j for i,j in zip(a,b))
def total(rows):return tuple(map(sum,zip(*rows))) if rows else (0,)*8
edges=((0,2),(1,3),(2,3),(3,4),(4,5),(5,6),(6,7))
C=tuple(tuple(2 if i==j else -int((min(i,j),max(i,j))in edges)for j in e)for i in e)
U=tuple(tuple(int(i==j)for j in e)for i in e)
M=[list(map(Fraction,C[i]+U[i]))for i in e]
for i in e:
 M[i]=[x/M[i][i] for x in M[i]]
 for j in e:
  if i!=j:M[j]=[x-M[j][i]*y for x,y in zip(M[j],M[i])]
inv=tuple(tuple(map(int,r[8:]))for r in M)
assert all(dot(C[i],inv[j])==U[i][j]for i in e for j in e)
@lru_cache(600000)
def norm(a):return sum(x*dot(r,a)for x,r in zip(a,inv)if x)
def dyn(r):return tuple(dot(r,row)for row in C)
def reflect(a,d,k):return tuple(x-k*y for x,y in zip(a,d))
roots=set();stack=list(U)
while stack:
 r=stack.pop()
 if r not in roots:
  roots.add(r);stack.extend(reflect(r,U[i],dot(r,C[i]))for i in e)
assert len(roots)==240
pos=[(r,bits(i for i in e if r[i]))for r in roots if min(r)>=0]
cc=load(R/'chambers.json');W=cc['columns']
paint={};cross={};flags={}
for l in gzip.open(R/'flags.gz'):
 r=l.split(b'|')
 if r[0]==b'B':
  b=int(r[1]);paint[b]=json.loads(r[2]);cross[b]=json.loads(r[3])
 if r[0]==b'F':flags[int(r[1])]=json.loads(r[2])
flags[255]=[0]*135
widx={b:cc['noncompact_masks'].index(bits(i for i in e if p[i]))for b,p in paint.items()}
assert len(set(widx.values()))==135
def act(a,path):
 for i in reversed(path):a=reflect(a,C[i],a[i])
 return a
@lru_cache(None)
def setup(t,b):
 posT=[r for r,s in pos if not s&~t]
 posK={r for r in posT if dot(r,paint[b])%2==0}
 compact=[(r,dyn(r))for r in posK if not any(sub(r,q)in posK for q in posK)]
 compact.sort()
 rL=dyn(total(posT));sig=dyn(total(list(posK)))
 assert all(dot(r,sig)==2 for r,d in compact)
 paths={b:()};stack=[b]
 while stack:
  i=stack.pop()
  for j in idx(t):
   b1=cross[i][j]
   if b1 not in paths:
    paths[b1]=paths[i]+(j,);stack.append(b1)
 assert set(paths)=={k for k,m in enumerate(flags[t])if m==flags[t][b]}
 spin=[sub(act(rL,p),sig)for p in paths.values()]
 assert len(set(spin))==len(spin) and all(dot(r,s)>=0 for s in spin for r,d in compact)
 return total(posT),rL,sig,paths,compact,spin
def dom(a,simples):
 while True:
  for r,d in simples:
   k=dot(r,a)
   if k<0:a=reflect(a,d,k);break
  else:return a
def prv(t,b,z,types,h,signature):
 sums,rL,sig,paths,compact,spin=setup(t,b)
 assert sig==tuple(signature),(t,b,sig,signature)
 aa=tuple(1-(z>>i&1) for i in e)
 assert h==dot(sums,aa)
 ell=tuple(rL[i]+2*aa[i]-2 for i in e);lim=norm(ell)
 def image(k):return total([W[k][i]for i in e if aa[i]])
 targets={}
 for j,p in paths.items():
  moved=act(ell,p)
  if any(dot(r,moved)<=0 for r,d in compact):continue
  w=widx[j];weight=image(w)
  assert not z&~cc['noncompact_masks'][w]
  if moved in targets:assert targets[moved]==weight
  targets[moved]=weight
 ans=collections.Counter()
 for mu,m in types.items():
  assert all(dot(r,mu)>=0 for r,d in compact)
  for s in spin:
   q=add(dom(sub(mu,s),compact),sig);n=norm(q)
   assert n>=lim,(t,b,mu,s,n,lim)
   if n==lim:ans[targets[q]]+=m
 return ans,image
