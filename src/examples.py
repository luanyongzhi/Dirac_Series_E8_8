"""The Levi calculation in Section 5 and both examples in Section 6."""
from pathlib import Path
import json, sys
from fractions import Fraction as F
import action as A
import roots as R
from census import seq
from restricted import rows,D

def canonical(lines):
    end=False
    for s in lines:
        if any(e in s.lower() for e in ['error:', 'evaluation aborted', 'bad_alloc', 'failure:']):
            raise ValueError(s)
        if s.startswith(('KEY|','SG|','FORM|','BRANCH|','IR|','SP|','ANCHOR|','TYPE|','EXAMPLES_END')):
            assert not end
            s=''.join(s.split())
            end=s=='EXAMPLES_END'
            yield s
    assert end

def check(path=None):
    saved=(D/'examples.txt').read_text().splitlines()
    if path:
        with Path(path).open(errors='replace') as f:assert list(canonical(f))==saved
    data={k:{} for k in ['SG','IR','SP']}
    keys={};low={};sizes={};terms=[]
    for line in canonical(saved):
        kind,*v=line.split('|')
        if kind=='KEY':
            x=int(v[0]);assert x not in keys and all(a.endswith('/1')for a in v[1:4])
            l,n,g=(seq(a[:-2])for a in v[1:4])
            keys[x]=(l,tuple(2*i for i in n),g)
            low[x]=list(map(tuple,json.loads(v[4])))
        elif kind=='TYPE':
            terms.append(v)
        elif kind in data:
            h,t,a,b=v;t=seq(t)
            assert t not in data[kind] and R.dom(t)==t
            data[kind][t]=int(h),int(a),int(b)
        elif kind!='EXAMPLES_END':
            assert kind not in sizes
            sizes[kind]=v
    [r]=[r for r in rows('signs_proper85.csv.gz') if int(r['row'])==605]
    assert sizes.pop('ANCHOR')==[r['x'],r['lambda']+'/1',r['twice_nu']+'/2',r['IC']+'/1',r['J'],r['closed_flag']]
    assert sorted(terms)==sorted([[r[q+'_height'],r[q+'_weight'],'1',p,n]
                                   for q,p,n in [('first','1','0'),('second','0','1')]])
    print('PASS P 605: ordinary multiplicities 1,1 and signatures (1,0),(0,1)')
    assert sizes=={'FORM':['44','false'],'BRANCH':['37']}
    assert set(keys)=={27575,91995}
    def match(r):
        x=int(r['x'])
        return x in keys and keys[x]==tuple(seq(r[k])for k in ['lambda','twice_nu','IC'])
    matched=[r for r in rows('full.csv.gz') if match(r)]
    assert sorted((int(r['x']),r['decision'])for r in matched)==[(27575,'form'),(91995,'tree')]
    want={(r['x'],r['component'],sum(1<<i for i,z in enumerate(seq(r['IC']))if not z)):low[int(r['x'])]for r in matched}
    for r in rows('lowest.csv.gz'):
        k=(r['x'],r['component'],int(r['Z']))
        if k in want:assert want.pop(k)==list(map(tuple,json.loads(r['weights_E8'])))
    assert not want
    [form]=[r for r in rows('signs_full85.csv.gz') if match(r)]
    assert int(form['x'])==27575 and keys[27575][2]==R.rc
    signs,br,sp=(data[k]for k in ['SG','IR','SP'])
    for name,a,b in [('first',1,0),('second',0,1)]:
        t=seq(form[name+'_weight'])
        assert signs[t]==(int(form[name+'_height']),a,b)
    assert len(br)==37 and all(h<=588 and a>0 and b==0 for h,a,b in br.values())
    assert {t:(h,a+b,0) for t,(h,a,b)in signs.items()}=={t:v for t,v in br.items()if v[0]<=556}
    assert set(sp)==set(R.spin.values()) and max(h for h,a,b in sp.values())==588
    for t,(h,a,b) in sp.items():assert (h,a,b)==br.get(t,(h,0,0))
    [t]=set(br)&set(sp)
    assert t==(-2,-2,3,2,-2,2,2,-2) and br[t]==(585,1,0) and R.sg[R.siginv[t]]==-1
    print('PASS x=27575: both signs, one spin type of multiplicity one in odd parity')
    [mu]=low[91995];m=A.d8(mu);g=keys[91995][2]
    h=A.sq(A.d8(g));H=A.floor(m);B=A.cas(m)-h
    assert (h,H,B)==(312,1596,980) and m==(28,8,8,8,8,8,8,-8)
    y=[(0,1),(18,2),(30,12)]
    cols=A.projections(m)
    assert len(cols)==8
    # Equal eigenvalues are harmless off the strict downward cone.
    assert all(A.quarter(A.dot(R.add(m,A.rho),A.Phi[j]))==5 for j in (23,30))
    assert all(i!=30 for i,_ in A.lower[23]) and all(i!=23 for i,_ in A.lower[30])
    c=sum(t*A.quarter(A.dot(m,A.Phi[i]))for i,t in y)
    v={j:F(B*sum(t*(p[i]-p[127-i])for i,t in y),den)-c
       for j,(n,p,den)in cols.items() if A.floor(n)>=H}
    assert v=={0:F(25681,4608),3:F(41,288),18:F(9641,96),23:-F(2113,6),30:F(7689,32)}
    a=min(t for j,t in v.items()if j!=23)
    assert a>0 and B*a/(a-v[23])==F(1148,2899)
    k=cols[23][0];s=(19,9,9,9,7,7,1,-1)
    assert k==(27,9,9,9,9,9,7,-7) and s in A.sigma
    # The difference has a zero coordinate, so all signs can be made positive in D8.
    diff=R.add(k,s,-1);assert 0 in diff
    gam=tuple(sorted(map(abs,diff),reverse=True))
    shift=(2,0,-1,2,1,0,1,0)
    assert gam==(8,6,6,2,2,0,0,0) and R.add(gam,A.rho)==A.d8(shift)
    orbit=R.add(shift,R.C[2],-shift[2])
    assert A.sq(A.d8(shift))==h and min(g)>=0 and orbit==(1,0,1,1,1,0,1,0)!=g
    print('PASS x=91995: conditional bound 1148/2899, common norm 312, different orbits')

if __name__=='__main__':
    assert len(sys.argv)<=2
    check(*sys.argv[1:])
