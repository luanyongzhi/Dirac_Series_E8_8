"""Regular lifts, translation and the exact character lattice."""
from pathlib import Path
from collections import Counter
from fractions import Fraction
from functools import lru_cache
import csv,gzip,hashlib,json
if not __debug__:raise RuntimeError("Enable Python assertions")
root=Path(__file__).resolve().parent
D=root.parent/'evidence'
nodes=range(8)
edges=(5,10,12,24,48,96,192)  # two bits for each edge, nodes 0 through 7
masks=[z for z in range(256) if not any(z & e == e for e in edges)]
assert len(masks)==58
allowed=[[z for z in masks if not z & ~u]for u in range(256)]
def seq(s):
    v=tuple(map(int,s[1:-1].split(',')))
    assert len(v)==8
    return v
def labels(z):return tuple(1-(z>>i&1)for i in nodes)
def bits(q):return sum((x&1)<<i for i,x in enumerate(q))
def act(y,a):return tuple(sum(y[i]*a[i*8+j]for i in nodes)for j in nodes)
def label(v):return '['+','.join(map(str,v))+']'
def token(x,p,u):
    raw=[x,label(p),label(Fraction(a,2)for a in u)]
    return hashlib.sha256(json.dumps(raw,separators=(',',':')).encode()).hexdigest()
@lru_cache(65536)
def image(a):
    # Enumerate the entire image of 1 - theta over F_2.
    span={0}
    for i in nodes:
        bit=(1<<i)^bits(a[i*8:i*8+8])
        if bit not in span:span.update([t^bit for t in span])
    return span
def exact(matrix,x,c,z,s,p,u):
    S,data=matrix[x]
    assert s==S and len(p)==len(u)==8
    a=memoryview(data).cast('b')
    g=labels(z)
    t=tuple(q-w for q,w in zip(p,g,strict=True))
    assert act(t,a)==tuple(-j for j in t)
    assert tuple(j-k for j,k in zip(g,act(g,a),strict=True))==tuple(u)
    b=bits(t)
    assert c==min(b^v for v in image(data))
def class_counts(matrix):
    # Independent of block enumeration and of the image() quotient code.
    # Row operations on 1-theta over F_2 give its rank.
    expected=[]
    for s,data in matrix:
        basis=[0]*8
        for j in nodes:
            t=bits(data[8*j:8*j+8])^(1<<j)
            while t:
                k=t.bit_length()-1
                if not basis[k]:
                    basis[k]=t
                    break
                t^=basis[k]
        d,r=divmod(8-sum(memoryview(data).cast('b')[::9]),2)
        assert r==0
        expected.append(1<<(d-sum(bool(t)for t in basis)))
    assert Counter(expected)=={1:269055,4:47250,16:3780,64:120,256:1}
    assert sum(expected)==526471
    return expected

def enumerate_lifts(matrix):
    need=class_counts(matrix)
    slots={}
    sources=set()
    flags=set()
    count=Counter()
    for row in csv.DictReader(gzip.open(D/'regular.csv.gz','rt')):
        b,j,x,c,s,u=map(int,row.values())
        assert 0<=s<256 and 0<=u<256 and 0<=c<256
        assert (b,j)not in sources and (x,c)not in flags
        assert 0<=x<len(need) and s==matrix[x][0] and need[x]>0
        assert 0<=b<3 and 0<=j<(1,73410,453060)[b]
        need[x]-=1
        if c:
            data=matrix[x][1]
            assert min(c^v for v in image(data))==c
            view=memoryview(data).cast('b')
            w=tuple(tuple(view[8*i:8*i+8]) for i in nodes)
            assert bits(lift(w,c))==c
        sources.add((b,j));flags.add((x,c))
        group='full'if s==255 else 'proper'
        count[group,'lifts']+=1
        for z in allowed[u]:
            count[group,'binary']+=1
            if z&s != u&s:continue
            assert (x,c,z)not in slots
            slots[x,c,z]=(b,j,s)
            count[group,'forced']+=1
    for group,n in [('full',(479079,6527396,130393)),('proper',(47392,763586,71693))]:
        v=tuple(count[group,k]for k in ('lifts','binary','forced'))
        assert v==n
        print('Regular, binary, forced',group,*v,flush=True)
    assert len(slots)==202086 and not any(need)
    print('PASS 320206 fibre counts, 526471 distinct integral classes',flush=True)
    return slots
def read_theta():
    matrices=[]
    for l in gzip.open(D/'theta.gz'):
        if l.startswith(b'X|'):
            _,i,s,raw=l.split(b'|')
            a=sum(json.loads(raw),[])
            assert len(matrices)==int(i)and len(a)==64 and max(map(abs,a))<128
            matrices.append((int(s),bytes(n%256 for n in a)))
    assert len(matrices)==320206
    return matrices


def vector(t,q=1):
    assert len(t)==8 and all(type(v)is int for v in t)
    if q==2 and not any(i%2 for i in t):q=1;t=[i//2 for i in t]
    w=1+max(len(str(x))for x in t)
    return '['+','.join(str(i).rjust(w)for i in t)+' ]/'+str(q)

def lift(w,c):
    from roots import zero,code,act,add
    def bitv(k):return tuple(k>>i&1 for i in nodes)
    def half(a):
        assert all(v%2==0 for v in a)
        return tuple(v//2 for v in a)
    # Determine an integral anti-invariant without using the real roots.
    # Write (p+theta p)/2 = (1+theta)a + 2b. Then p-2(a+b) works.
    if not c:return zero
    p=bitv(c);u=half(add(p,act(p,w)))
    y=code(u);k=0;basis=[]
    for i,r in enumerate(w):
        a=code(r)^(1<<i);t=1<<i
        for b,m in basis:
            if a^b<a:a^=b;t^=m
        if a:basis.append((a,t))
    for a,t in basis:
        if y^a<y:y^=a;k^=t
    assert y==0
    k=bitv(k)
    v=add(add(p,u,-1),add(act(k,w),k,-1))
    assert add(v,act(v,w))==zero
    return v
