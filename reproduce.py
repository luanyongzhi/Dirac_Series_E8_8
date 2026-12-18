"""Replay the finite part of the classification from the recorded inputs."""
from pathlib import Path
import sys, argparse, csv, gzip, hashlib, json, io, time
from collections import Counter, defaultdict
if not __debug__ or sys.version_info < (3, 10):
    raise SystemExit("Use Python 3.10 or later without -O")
ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / 'src'))
import census as C
import roots as R
import levi as L
import action as A
from color import score
from restricted import rows, windows, signed
D = ROOT/'evidence'
def text(a):return json.dumps(a,separators=(',',':'))
def digest(b):return hashlib.sha256(b).hexdigest()
def var(r):return int(r['x']),int(r['component'])
def key(r):
    x,c=var(r)
    return x,c,C.seq(r['lambda']),C.seq(r['twice_nu']),C.seq(r['IC'])
def coordinate(matrix,r,S,z):
    x,c,l,v,g=key(r)
    assert g==C.labels(z)
    C.exact(matrix,x,c,z,S,l,v)
    return x,c,z

def sources(matrix,original):
    refs={};raw={}
    for r in rows('unitary_input4132.csv'):
        x,c,l,v,g=key(r)
        S,z=int(r['support']),int(r['zeros'])
        k=coordinate(matrix,r,S,z)
        line=int(r['Miller_line'])
        row=f'void: big_unitary_hash.long_match(parameter(G0,{x},{C.vector(l)},{C.vector(v,2)}),j)'.encode()
        assert k not in refs and line not in raw
        assert digest(row)==r['Miller_line_sha256_trimmed']
        assert (S==255)==(r['role']=='FS')==bool(r['FS_case'])
        refs[k]=r;raw[line]=row
    assert len(refs)==4132
    if original:
        h=hashlib.sha256()
        with original.open('rb')as f:
            for i,line in enumerate(f,1):
                h.update(line)
                if i in raw:assert raw.pop(i)==line.strip()
        assert not raw and h.hexdigest()==json.loads((D/'sources.json').read_bytes())['Miller_sha256']
        print('PASS original Miller file')
    print('PASS 4,132 external parameter records and trimmed line hashes',flush=True)
    return refs

def signed_keys(kind,raw,matrix,factors):
    from functools import lru_cache
    ans={};width=Counter();diff=zeros=edge=0;records={}
    minors=Counter();mixed=0
    rc=tuple(sum(r[i]for r in R.R)for i in range(8))
    assert all(v%2==0 for v in rc)
    rc=tuple(v//2 for v in rc)
    @lru_cache(None)
    def rho2(j):
        q=R.total(r for r in R.R if not R.support(r)&~j)
        return q,R.act(q,R.C)
    def sq(w):return A.sq(A.d8(w))
    def plus(w,x):return R.add(w,C.act(w,memoryview(matrix[x][1]).cast('b')))
    for r,w,d,t,det in signed(kind,raw):
        k=key(r);x,c,l,v,g=k;j=int(r['J']);b=int(r['closed_flag'])
        assert k not in ans and int(r['Z'])==C.bits(1-u for u in g)
        assert j==matrix[x][0]|int(r['Z']) and d>=0
        assert (kind=='full')==(matrix[x][0]==255)
        ans[k]=j,int(r['row'])
        i=int(r['row'])
        assert i not in records
        terms=t+[r[n]for n in ('first_weight','second_weight','second_plus','second_minus')]
        records[i]=(' '.join([str(i),*terms])+'\n').encode('ascii')
        width[w]+=1
        a=int(t[8]);q=int(r['second_minus']);p=int(r['second_plus'])
        assert int(t[4])==1  # normalisation of the archived pairs
        minors[det]+=1
        mixed+=int(p>0 and q>0)
        diff+=a!=p+q;zeros+=a==0
        if kind=='proper' and int(r['row'])==605:
            assert (x,j,int(t[0]),int(t[5]),int(t[4]),a,int(t[9]),p,q)==(2348,30,9,10,1,0,-2,0,1)
        bound=min(sq(plus(l,x))+d,4*sq(g))
        ph=[];par=[];cor,rr=rho2(j)
        for off,side in [(0,'first'),(5,'second')]:
            y=int(t[off+1]);z=C.seq(t[off+2])
            # Lemma 5.2. The final involution acts as -1 on its support.
            real=matrix[y][0]
            assert (real & ~j)==0
            assert all(plus(R.C[i],y)==R.zero and z[i]==0 for i in R.ind(real))
            assert plus(z,y)==R.add(z,z)
            u=plus(R.add(z,R.rho),y)
            assert all(u[i]>=0 for i in R.ind(j))
            assert R.dot(cor,u)==2*int(t[off]) and sq(u)<=bound
            if off:edge+=sq(u)==bound
            ph.append(R.dot(plus(R.add(z,rr),y),R.add(cor,factors[y],2)))
            par.append(R.dot(C.seq(r[side+'_weight']),R.add(rc,factors[b])))
        assert (ph[0]-ph[1]-4*(par[0]-par[1]))%8==0
    check=json.loads((D/'sources.json').read_bytes())['atlas20_recheck']
    assert digest(b''.join(records[i]for i in sorted(records)))==check['projection_check'][kind]
    if kind=='full':
        assert minors=={-2:160,-4:9} and mixed==84
        assert width=={256:59,3:3,4:1,5:101,6:3,8:2} and (diff,zeros,edge)==(168,71,9)
    else:
        assert minors=={-2:28867,-4:675,-6:118,-8:13} and mixed==575
        assert width=={256:29673} and (diff,zeros,edge)==(18586,13724,217)
    assert sum(minors.values())==len(ans)
    print('PASS',kind,'nonzero determinants',len(ans),dict(sorted(minors.items(),reverse=True)),
          'mixed second spaces',mixed,flush=True)
    print('PASS',kind,'widths',dict(width),'ordinary coefficient differs, zero, on cut',diff,zeros,edge,flush=True)
    return ans

def torus():
    factors=[]
    for line in gzip.open(D/'grading_torus.log.gz','rt'):
        if line.startswith('TF|'):
            _,i,f,_=line.split('|')
            assert int(i)==len(factors) and f.endswith('/1')
            factors.append(C.seq(f[:-2]))
    assert len(factors)==320206
    return factors

def whole(matrix,slots,refs,raw,factors):
    low={(*var(r),int(r['Z'])):json.loads(r['weights_E8']) for r in rows('lowest.csv.gz')}
    assert len(low)==130393
    signs=signed_keys('full',raw,matrix,factors)
    trees={};extra={}
    for i,h,t in map(json.loads,gzip.open(D/'separators.jsonl.gz')):
        bag,k=(trees,(tuple(t[0]),h)) if i==-1 else (extra,i)
        assert k not in bag
        bag[k]=t
    assert len(trees)==12510 and len(extra)==88
    force={i:(a,o,s)for i,a,o,s in map(json.loads,gzip.open(D/'force51.jsonl.gz'))}
    indices={}
    for line in gzip.open(D/'index228.gz','rt'):
        i,tag,q,g,*rest=line.split('|')
        assert tag=='E8TERM' and int(q) and int(i)not in indices
        indices[int(i)]=json.loads(g),int(q)
    assert len(indices)==228 and len(force)==51
    count=Counter();hits={};tot=0;used=set();ids=set();steps=Counter()
    for r in rows('full.csv.gz'):
        x,c,l,v,g=key(r);z=C.bits(1-u for u in g);k=coordinate(matrix,r,255,z)
        assert slots.pop(k)==(int(r['block']),int(r['lift']),255)
        assert C.token(x,l,v)==r['token']
        h=A.sq(A.d8(g));i=int(r['row'])
        assert i not in ids
        ids.add(i)
        types={A.d8(t) for t in low.pop(k)}
        tot+=len(types)
        assert types and all(A.dominant(t)for t in types)and len({A.floor(t)for t in types})==1
        method,s=r['decision'],r['witness']
        count[method]+=1
        if method=='pencil':
            t,n,j,v0=s.split();m=A.d8(C.seq(t))
            assert m in types and 0<=int(n)<=10 and 0<=int(j)<135
            assert not(x==320205 and c==z==0)
            assert A.dirac(R.add(m,A.Phi[0],int(n)),A.sigma[int(j)])==int(v0)<h
        elif method=='parity':
            assert {m[0]%2 for m in types}=={0,1}
        elif method in ('local','tree'):
            m=C.seq(s)
            assert m in types
            if i in extra:
                tree=extra.pop(i);assert tuple(tree[0])==m
                A.decision(tree,h,A.floor(m))
            else:
                tree=trees[m,h]
                if (m,h)not in used:
                    A.decision(tree,h,A.floor(m));used.add((m,h))
            assert bool(tree[2])==(method=='tree')
        elif method=='form':
            assert signs.pop(key(r))==(255,i)
        else:
            assert method=='member'
            ref=refs.pop(k);j=int(s)
            assert key(ref)==key(r) and int(ref['FS_case'])==j and j not in hits
            if j in force:
                steps.update(A.verify((h,types),*force.pop(j)))
                proof=['force51','','']
            else:
                gamma,q=indices.pop(j)
                assert A.sq(A.d8(R.add(gamma,R.rc)))==h
                assert R.dom(tuple(gamma))==tuple(gamma)
                y=R.add(gamma,R.rc)
                for _ in range(121):
                    if min(y)>=0:break
                    m=y.index(min(y));y=R.add(y,R.C[m],-y[m])
                assert y==g
                proof=['index',text(gamma),q]
            hits[j]=[j,x,c,text(l),text(v),text(g),r['token'],ref['Miller_line'],ref['Miller_line_sha256_trimmed'],*proof]
    assert not (low or signs or extra or force or indices) and tot==265088
    assert len(used)==len(trees)
    print('Strict separator inequalities',A.stats['strict'])
    assert count==dict(pencil=69387,parity=31329,local=28832,tree=397,form=169,member=279)
    assert steps==dict(action=50,column=409343,equal=419,pencil=1,positive=322204,row=9747,strict=336,top=354)
    print('PASS full support',dict(count),'lowest types',tot,flush=True)
    print('PASS 228 index terms and 51 nonvanishing certificates',dict(steps),flush=True)
    return [hits[i] for i in range(279)]

def table(name,items):
    buf=io.StringIO()
    writer=csv.writer(buf,lineterminator='\n')
    writer.writerow((ROOT/name).read_text().splitlines()[0].split(','))
    writer.writerows(items)
    actual=buf.getvalue().encode('ascii')
    expected=(ROOT/name).read_bytes()
    if actual!=expected:
        for i,(a,b) in enumerate(zip(actual.splitlines(),expected.splitlines()),1):
            if a!=b:raise ValueError((name,i,a,b))
        raise ValueError((name,'length or line endings'))
    print('PASS',name,len(items),digest(actual))
    return actual

def integrity():
    records=(ROOT/'SHA256SUMS.txt').read_text().splitlines()
    assert records
    for ln in records:
        h,n=ln.split('  ',1)
        if digest((ROOT/n).read_bytes())!=h:raise ValueError('Digest mismatch: '+n)
    source=json.loads((D/'sources.json').read_bytes())['atlas20_recheck']
    assert digest((ROOT/source['projection_program']).read_bytes())==source['projection_source_sha256']
    print('PASS manifest',len(records),flush=True)

def main():
    import strings
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--check-only',action='store_true',help='Check release files only')
    ap.add_argument('--miller',type=Path,help='Also compare the original .at file as bytes')
    ap.add_argument('--out',type=Path,help='Write the regenerated tables in a NEW directory')
    args=ap.parse_args()
    if args.check_only and (args.out or args.miller):ap.error('Use --check-only alone')
    if args.out and args.out.exists():ap.error('Output directory must be new')
    start=time.monotonic()
    integrity()
    if args.check_only:return
    matrix=C.read_theta();slots=C.enumerate_lifts(matrix);raw=windows();factors=torus()
    refs=sources(matrix,args.miller)
    fs=whole(matrix,slots,refs,raw,factors)
    st,w= strings.lookup(matrix,slots,refs,signed_keys('proper',raw,matrix,factors))
    assert not slots and not raw and not refs
    import examples
    examples.check()
    fixed=[['FS',*r[:3],*r[3:6],text(list(range(8))),'[]','[]',1,0,'','']for r in fs]
    ans={'FS279.csv':fs,'series6288.csv':fixed+st,'walls914.csv':w}
    data={n:table(n,t)for n,t in ans.items()}
    if args.out:
        args.out.mkdir()
        for n,t in data.items():(args.out/n).write_bytes(t)
    print('PASS 279 fully supported members, 6009 strings, 40039 positive proper regions')
    print('Elapsed seconds',round(time.monotonic()-start,2))

if __name__=='__main__':main()
