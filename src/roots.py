"""Root and compact chamber arithmetic."""
from functools import lru_cache
assert __debug__
I=255
V=range(8)
edge=((0,2),(1,3),(2,3),(3,4),(4,5),(5,6),(6,7))
C=tuple(tuple(2*(i==j)-int((min(i,j),max(i,j))in edge)for j in V)for i in V)
e=tuple(tuple(int(i==j)for j in V)for i in V)
rho=(1,)*8;zero=(0,)*8
def code(x):return sum((a%2)<<i for i,a in enumerate(x))
A=list(map(code,C))
@lru_cache(None)
def ind(m):return tuple(i for i in V if m>>i&1)
def subs(m):
 v=m
 while True:
  yield v
  if not v:break
  v=(v-1)&m
def grow(start,step):
 a=list(start);seen=set(a)
 for x in a:
  for k in step(x):
   if k not in seen:a.append(k);seen.add(k)
 return set(a)
def components(j):
 while j:
  t=sum(1<<i for i in grow([ind(j)[0]],lambda i:ind(A[i]&j)))
  yield t;j^=t
def indep(k):return all(A[i]&k==0 for i in ind(k))
def add(a,b,n=1):return tuple(u+n*v for u,v in zip(a,b,strict=True))
def dot(a,b):return sum(u*v for u,v in zip(a,b,strict=True))
def total(x):return tuple(map(sum,zip(zero,*x)))
def act(a,f):return tuple(dot(a,x)for x in zip(*f,strict=True))
def sroot(r,i):return add(r,e[i],-dot(r,C[i]))
def parity(p,r):return (p&code(r)).bit_count()&1
def support(r):return sum((x!=0)<<i for i,x in enumerate(r))
def enumerate_roots():
 a=grow([e[0]],lambda r:(sroot(r,i)for i in V))
 assert len(a)==240 and all(dot(act(v,C),v)==2 for v in a)
 return sorted((r for r in a if min(r)>=0),key=lambda r:(sum(r),r))
R=enumerate_roots()
pos=[(support(r),code(r),r)for r in R]
K=[r for r in R if sum(r)%2==0]
rc=tuple(x//2 for x in act(total(K),C))
assert rc==(1,0,0,1,0,1,0,1)and len(K)==56
simple=[(r,act(r,C)) for r in K if all(add(r,s,-1)not in K for s in K)]
assert len(simple)==8
def dom(v):
 while True:
  for r,a in simple:
   h=dot(v,r)
   if h<0:
    v=add(v,a,-h);break
  else:return v
def orbit(J,p):return grow([p],lambda u:(u^A[i] for i in ind(u&J)))
def charts():
 # A matrix has the images of the fundamental weights as its rows.
 w={I:e};sg={I:1};a=[I]
 for p in a:
  for i in ind(p):
   q=p^A[i];m=list(w[p]);m[i]=add(m[i],act(C[i],m),-1);m=tuple(m)
   if q in w:assert w[q]==m and sg[p]==-sg[q]
   else:w[q]=m;sg[q]=-sg[p];a.append(q)
 assert len(w)==135
 spin={p:add(total(m),rc,-1)for p,m in w.items()}
 assert len(set(spin.values()))==135 and all(dom(v)==v for v in spin.values())
 return w,sg,spin
W,sg,spin=charts()
siginv={v:k for k,v in spin.items()}
