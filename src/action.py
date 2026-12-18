"""A direct column test in type D8. All quantities are exact.
Read no previously computed Clebsch--Gordan coefficients.
Doubled D8 coordinates throughout. The integer y's are merely witnesses.
"""
from pathlib import Path
from math import prod,lcm
from fractions import Fraction as Q
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import combinations,product
import csv,gzip,json,sys,time
from roots import C,rc,spin,R,act,add,dot
assert __debug__
def quarter(a):
 q,r=divmod(a,4)
 assert not r
 return q
def sq(m):return quarter(dot(m,m))
def unit(i):return tuple(int(i==k)for k in range(8))
def d8(x):
 # Simple compact coroots in chain order, with the two branch nodes last.
 k=[sum(x[t]for t in a)for a in ((1,2,3,4),(5,6),(3,4),(0,2),(1,3),(4,5),(2,3),(6,7))]
 y=[k[7]-k[6],k[7]+k[6]]
 for a in reversed(k[:6]):y.append(y[-1]+2*a)
 return tuple(y[::-1])
rho=d8(rc);delta=tuple(d8(t)for t in C)
assert rho==tuple(range(14,-1,-2))and d8(unit(7))==(1,)*8
assert all(dot(delta[i],delta[j])==4*C[i][j] for i,j in product(range(8),repeat=2))
roots=[(j,k,e)for j,k in combinations(range(8),2)for e in (-1,1)]
pos={tuple(2*(int(t==j)+e*int(k==t))for t in range(8))for j,k,e in roots}
Phi=sorted([w for w in product((1,-1),repeat=8)if prod(w)==1],key=lambda w:(dot(rho,w),w),reverse=True)
assert {d8(act(t,C)) for t in R if sum(t)%2==0}==pos
assert {d8(act(tuple(j*s for j in t),C))for t in R if sum(t)%2 for s in (1,-1)}==set(Phi)
assert len(Phi)==128 and all(Phi[127-i]==tuple(-t for t in m)for i,m in enumerate(Phi))
sigma=sorted(d8(w)for w in spin.values())
def dominant(a):return all(s>=t for s,t in zip(a[:6],a[1:7]))and a[6]>=abs(a[7])
assert all(dominant(t)for t in sigma)and len(set(sigma))==135
def dirac(m,t):
 v=sorted((abs(a-b)for a,b in zip(m,t)),reverse=True)
 # The sign of the last coordinate is immaterial since rho[-1]=0.
 return quarter(sum((u+a)**2 for u,a in zip(v,rho)))
@lru_cache(None)
def least(m):return min(dirac(m,v)for v in sigma)
def floor(m):return sq(add(m,rho,2))
def cas(m):return sq(add(m,rho))+480
def dim(m):
 # D8 alternating determinant, using squares of doubled orthogonal coordinates.
 v=add(m,rho)
 return prod(v[i]**2-v[j]**2 for i,j in combinations(range(8),2))
base=dim((0,)*8)
up=[]
for i,a in enumerate(Phi):
 u=[j for j,t in enumerate(Phi)if add(t,a,-1)in pos]
 assert all(j<i for j in u)
 up.append(tuple(u))
lower=[]
for j in range(128):
 z={j};c=[]
 for i in range(j+1,128):
  before=tuple(k for k in up[i]if k in z)
  if before:z.add(i);c.append((i,before))
 lower.append(c)
stats=Counter()
@lru_cache(1536)
def projections(m):
 assert dominant(m)
 nu=add(m,rho)
 h=[quarter(dot(nu,t))for t in Phi]
 a=[quarter(dot(m,t))for t in Phi]
 assert all(h[i]+len(up[i])==a[i]+14 for i in range(128))
 u=dim(m)
 assert u>0 and not u%base
 dims=0;c={}
 for j,t in enumerate(Phi):
  n=add(m,t)
  if not dominant(n):continue
  b=dim(n);assert b>0 and b%base==0
  dims+=b
  # Forward propagation on all positive-root steps, scaled by the product
  # of the distinct gaps occurring on the strict lower cone.
  p=[0]*128;z=prod({h[j]-h[i] for i,k in lower[j]})
  assert z>0
  p[j]=z
  for i,upper in lower[j]:
   v=sum(p[k]for k in upper)
   p[i],r=divmod(v,h[j]-h[i]);assert not r and p[i]>0
  denj=sum(p)
  c[j]=(n,p,denj)
 assert dims==128*u
 return c

def decision(tree,h,H):
 m,y,children=tree;m=tuple(m)
 B=cas(m)-h
 assert floor(m)>=H and B>0
 assert len(dict(y))==len(y)and all(0<=i<64 and type(t)is int and t for i,t in y)
 const=sum(v*quarter(dot(m,Phi[i]))for i,v in y)
 cand={tuple(t[0]):t for t in children}
 assert len(cand)==len(children)
 for j,(n,p,k)in projections(m).items():
  if floor(n)<H:continue
  if n in cand:
   decision(cand.pop(n),h,H)
   continue
  g=sum(v*(p[i]-p[127-i])for i,v in y)
  assert B*g>const*k
  stats['strict']+=1
 assert not cand

def vec(m):
 assert len(m)==8 and all(type(i)is int for i in m)
 m=tuple(m)
 assert dominant(m)
 return m
def evaluations(m,h,y):
 assert len(y)==len(dict(y))and all(type(j)is type(t)is int and 0<=j<64 and t for j,t in y)
 B=cas(m)-h
 assert B>0
 const=sum(t*quarter(dot(m,Phi[j]))for j,t in y)
 for a,(n,p,s)in projections(m).items():
  score=B*sum(t*(p[j]-p[127-j])for j,t in y)-const*s
  yield a,n,score
def verify(data,anchor,ops,stops,target=None):
 h,E=data
 a=vec(anchor);assert a in E
 H=floor(a);ban=set();k=Counter()
 for m,t,j in stops:
  m=vec(m)
  assert m not in ban and type(j)is type(t)is int and 0<=j<135 and 0<=t<=10
  assert t==0 or h<620
  v=dirac(add(m,Phi[0],t),sigma[j]);assert v<=h
  if target is not None and v==h:assert add(m,Phi[0],t)==target
  k['equal'if v==h else 'strict']+=1;ban.add(m)
 assert k['equal']>0
 if not ops:
  assert a in ban
  k['pencil']+=1
  return k
 assert h<620 and a not in ban
 kill=set();dead=set()
 def missing(m):
  return m in dead or m in ban or floor(m)<H or (floor(m)==H and m not in E)
 for m,y in ops:
  m=vec(m)
  if y=='top':
   n=add(m,Phi[0])
   assert (m,0)in kill or missing(n)
   dead.add(m);k['top']+=1
  else:
   k['row']+=1
   for j,n,v in evaluations(m,h,y):
    k['column']+=1
    if v<0:
     assert (m,j)in kill or missing(n)
    elif v>0:
     kill.add((m,j));kill.add((n,127-j));k['positive']+=1
 assert a in dead or (a,0)in kill or missing(add(a,Phi[0]))
 k['action']+=1
 return k
