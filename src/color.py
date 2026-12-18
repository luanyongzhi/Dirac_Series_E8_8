"""Intrinsic description of parabolic orbits on the 135 colors.
All counts are from the diagram. Pairs are checked against the
simple-reflection traversal, including inactive components.
"""
from roots import I,ind,A,C,V,components,subs,code,orbit,W,grow,pos,parity
from functools import lru_cache
from collections import Counter
assert __debug__
@lru_cache(None)
def nb(t):
    m=0
    for i in ind(t):m^=A[i]
    return m
assert len({nb(i)for i in range(256)})==256
@lru_cache(None)
def q(t):return (t.bit_count()+sum((A[i]&t).bit_count()for i in ind(t))//2)%2
@lru_cache(None)
def pieces(j):return tuple(components(j))
@lru_cache(None)
def chain(j):
    a=ind(j)
    if any((A[i]&j).bit_count()>2 for i in a):return ()
    i=min(i for i in a if (A[i]&j).bit_count()<=1)
    path=[]
    while True:
        path.append(i);j^=1<<i
        if not j:return tuple(path)
        (i,)=ind(j&A[i])
@lru_cache(None)
def balance(j,p,t):
    path=chain(j)
    if not path:return True
    # Antiderivative of the colors on a path and the boundary of t.
    z=[0];v=[0]*(len(path)+1)
    for k,i in enumerate(path):
        z.append(z[-1]^(p>>i&1))
        x=t>>i&1;v[k]^=x;v[k+1]^=x
    return sum(z)==sum(a^b for a,b in zip(z,v,strict=True))
@lru_cache(None)
def test(j,p,t):
    assert j and not(p|t)&~j
    if q(t)!=(p&t).bit_count()%2:return 1
    if not balance(j,p,t):return 2
    if (not p and t)or (p and not (p^nb(t))&j):return 3
    return 4
@lru_cache(None)
def possible(j,p):
    # Level 0 means that even the linear system is inconsistent.
    # Values 1,2,3 give the first further obstruction. Value 4
    # gives an actual reachable color.
    out=[]
    for t in subs(j):
        level=min((test(k,p&k,t&k)for k in pieces(j)),default=4)
        out.append((p^nb(t),level))
    return tuple(out)
def score(j,p,z):
    return max((k for a,k in possible(j,p)if not z&~a),default=0)
