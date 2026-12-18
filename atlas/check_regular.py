"""Match the three regular Atlas blocks to the census used by reproduce.py."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import census as C
from restricted import rows
if not __debug__ or sys.version_info<(3,10):raise SystemExit('Python 3.10+, no -O')
def vector(s,factor):
    t,_,d=s.partition('/')
    d=int(d or 1)
    v=C.seq(t)
    assert d>0 and all(x*factor%d==0 for x in v)
    return tuple(x*factor//d for x in v)
def check(stream):
    matrix=C.read_theta()
    remaining={(int(r['block']),int(r['j'])):r for r in rows('regular.csv.gz')}
    assert len(remaining)==526471
    current=None
    ready=False
    next_start=[0,0,0]
    totals=[1,73410,453060]
    for line in stream:
        s=line.strip()
        if s.startswith('START|'):
            _,b,n,i,j=s.split('|')
            b,n,i,j=map(int,(b,n,i,j))
            assert current is None and 0<=b<3 and i==next_start[b]<j<=n==totals[b]
            current=(b,i,j)
            ready=False
        if s.startswith('REG|'):
            _,b,j,x,S,U,V,l,v=s.split('|')
            b,j=int(b),int(j)
            assert current and b==current[0] and j==next_start[b]<current[2]
            next_start[b]+=1
            r=remaining.pop((b,j))
            assert (x,S,U)==(r['x'],r['S'],r['U']) and U==V
            C.exact(matrix,int(x),int(r['parity_class']),0,int(S),vector(l,1),vector(v,2))
        if s.startswith('END|'):
            triple=tuple(map(int,s.split('|')[1:]))
            assert current and triple==current and next_start[current[0]]==current[2]
            current=None
        if s=='AUDIT_COMPLETE':
            assert not current
            ready=True
    assert ready and next_start==totals and not remaining
    print('PASS 526471 regular parameters')
if __name__=='__main__':check(sys.stdin)
