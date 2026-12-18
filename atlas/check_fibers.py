"""Generate an Atlas input, or check its complete transcript."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import roots as R
import levi as L
from restricted import rows,D

def tests():
    for f in ('empty87.csv','levi.csv.gz','signs_proper85.csv.gz'):
        for r in rows(f):
            yield tuple(int(r[n]) for n in ('x','closed_flag','J'))

code="""<groups.at
<parabolics.at
set G=E8_s
set check_fiber(int i,int x,int b,[int] J)=void:
 let y=maximal(J,KGB(G,x)) in
 assert(y=maximal(J,KGB(G,b)),"fiber mismatch");
 prints("FIB|",i,"|",x,"|",b,"|",#y)"""
if __name__=='__main__':
    assert __debug__ and len(sys.argv)<=2
    if len(sys.argv)==1:
        print(code)
        for i,(x,b,j)in enumerate(tests()):print(f'check_fiber({i},{x},{b},{list(R.ind(j))})')
        print('prints("FIB_END")\nquit')
    else:
        todo=list(tests());end=False;seen=0
        prefix=(D/'empty_fibers.txt').read_text().splitlines()
        assert len(todo)==33613 and len(prefix)==87
        for line in open(sys.argv[1],errors='replace'):
            assert not any(v in line.lower()for v in ['error:','bad_alloc','evaluation aborted','failure:'])
            if line.startswith('FIB|'):
                assert not end
                i,x,b,y=map(int,line.split('|')[1:])
                assert i==seen and (x,b)==todo[i][:2]
                j=todo[i][2]
                if j!=255:assert L.flags[j][b]==y
                if i<87:assert line.strip()==prefix[i]
                seen+=1
            if line.strip()=='FIB_END':
                assert not end and seen==len(todo)
                end=True
        assert end
        print('PASS Atlas flag projections',seen)
