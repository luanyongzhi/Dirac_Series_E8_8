"""Reconstruct the family domains, including simultaneous boundary values."""
import csv,json,gzip
from collections import Counter,defaultdict
import roots as R
import census as C
import levi as L
from color import score
from restricted import rows
def enc(x):return json.dumps(x,separators=(',',':'))

def lookup(matrix,slots,refs,signs):
    anchors=defaultdict(dict)
    for r in rows('proper.csv.gz'):
        x,c,s,a,z,b,i=map(int,(r[t]for t in ('x','component','S','A','Z','block','lift')))
        assert slots.pop((x,c,z))==(b,i,s) and a==z&s and s!=255
        l,v,g=map(C.seq,(r['lambda'],r['twice_nu'],r['IC']))
        assert g==C.labels(z) and z not in anchors[x,c]
        C.exact(matrix,x,c,z,s,l,v)
        anchors[x,c][z]=(s,a,l,v,g,r['decision'],b,i)
    assert len(anchors)==22205
    colors=L.cc['noncompact_masks']
    assert sorted(colors)==sorted(R.W) and len(colors)==135
    for j,p in enumerate(colors):
        assert tuple(map(tuple,L.W[j]))==R.W[p]
    chars=defaultdict(set)
    for s,flags in L.flags.items():
        if s<255:
            for b,x in enumerate(flags):
                if matrix[x][0]==s:chars[x,0].add(b)
    assert len(chars)==2156
    spectra={};base={}
    for k,bs in chars.items():
        s,a,*_=anchors[k][0]
        assert not a
        spectra[k]={L.widx[i] for i in bs}
        base[k]=min(bs)
    for r in rows('levi.csv.gz'):
        k=(int(r['x']),int(r['component']))
        s,a,b,h=map(int,(r[n]for n in ('J','Z','closed_flag','height')))
        assert k not in spectra and anchors[k][a][:2]==(s,a)
        assert L.flags[s][b]==int(r['flag_P'])
        ref=refs.pop((*k,a));assert ref['role']=='interior'
        *_,sig,paths,compact,spin=L.setup(s,b)
        types={tuple(2*u for u in t):1 for t in json.loads(r['compact_types'])}
        answer,image=L.prv(s,b,a,types,h,sig)
        assert answer
        spectra[k]={j for j,p in enumerate(colors)if not a&~p and image(j) in answer}
        assert {image(j)for j in spectra[k]}==set(answer)
        base[k]=b
    assert len(spectra)==6009
    # The archived representatives choose one chamber for each distinct weight.
    chambers={}
    for r in rows('interiors.csv'):
        k=int(r['x']),int(r['component'])
        s,a=int(r['S']),int(r['A'])
        assert anchors[k][a][:2]==(s,a) and k not in chambers
        ids=json.loads(r['chamber_ids'])
        assert [colors[j]&~s for j in ids]==json.loads(r['survival_masks'])
        available=0
        for z in anchors[k]:available|=z^a
        # Lifts in the stabilizer may change the colors of neighbors of A.
        # Only exterior nodes in admissible zero sets enter the test.
        def image(j):return R.act(C.labels(a),R.W[colors[j]]),colors[j]&available
        assert {image(j)for j in ids}=={image(j)for j in spectra[k]} and set(ids)<=spectra[k],(k,ids,spectra[k])
        q=int(r['base_flag'])
        assert 0<=q<135 and L.flags[s][q]==L.flags[s][base[k]],(k,q,base[k])
        base[k]=q
        chambers[k]=ids
    assert chambers.keys()==spectra.keys()
    empty={}
    fibers=(C.D/'empty_fibers.txt').read_text().splitlines()
    assert len(fibers)==87
    for n,r in enumerate(rows('empty87.csv')):
        x,c,t,z,b=map(int,(r[n]for n in ('x','component','J','Z','closed_flag')))
        s,a,_,_,_,_,blk,j=anchors[x,c][z]
        assert (blk,j)==(int(r['block']),int(r['lift'])) and s|z==t
        assert t<255 and fibers[n]==f'FIB|{n}|{x}|{b}|{L.flags[t][b]}'
        assert not any(not z&~colors[L.widx[i]] for i in L.setup(t,b)[3])
        assert (x,c,z)not in empty
        empty[x,c,z]=True
    assert len(empty)==87
    table=[];walls=[];count=Counter();grid=Counter()
    where=Counter()
    methods=['linear','quadratic','path','inactive','occurrence']
    for k,zs in sorted(anchors.items()):
        x,c=k;s,a,*_=next(iter(zs.values()))
        assert a in zs
        allow=set();deny=set();free=0
        for z,(j,ai,l,v,g,claimed,blk,i) in zs.items():
            assert (j,ai)==(s,a)
            ext=z^a;free|=ext
            if k in spectra:
                if any(not z&~colors[q]for q in spectra[k]):
                    expected='member';allow.add(ext);grid[s.bit_count(),ext.bit_count()]+=1
                else:
                    expected='wall';deny.add(ext)
                count['char' if k in chars else 'other',expected]+=1
            elif empty.pop((x,c,z),False):expected='empty'
            else:
                assert signs.pop((x,c,l,v,g))[0]==s|z
                expected='form'
            where[expected,bool(ext),(s|z)==255]+=1
            count[expected]+=1
            assert expected==claimed,(k,z,claimed,expected)
        if k not in spectra:continue
        assert 0 in allow and {z^a for z in zs}=={t for t in R.subs(free)if R.indep(t|a)}
        minimal=sorted(y for y in deny if not any(o!=y and not o&~y for o in deny))
        assert {t^a for t in zs if not any(not y&~(t^a)for y in minimal)}==allow
        q=base[k];p=colors[L.widx[q]]
        g=C.labels(a);v=zs[a][3]
        buf=memoryview(matrix[x][1]).cast('b')
        w=[tuple(buf[8*i:8*i+8])for i in range(8)]
        l=R.add(g,C.lift(w,c))
        C.exact(matrix,x,c,a,s,l,v)
        table.append(['string',f'x{x}c{c}',x,c,enc(l),enc(v),enc(g),enc(R.ind(s)),enc(R.ind(free)),
                      enc([R.ind(t)for t in minimal]),len(allow),len(deny),q,enc(R.ind(p))])
        for t in minimal:
            walls.append([x,c,enc(R.ind(a)),enc(R.ind(t)),methods[score(s,p,t|a)],q,enc(R.ind(p))])
    assert where['form',False,False]==16135 and where['form',True,False]==5696
    assert where['form',True,True]==7842 and where['empty',False,False]==61 and where['empty',True,False]==26
    assert where['member',True,True]==1209 and where['wall',True,True]==7
    print('PASS 21831 proper-Levi forms, 7842 in G over proper support, 1209 singleton faces')
    assert not signs and not empty and count['empty']==87 and count['form']==29673
    assert count['char','member']==26172 and count['char','wall']==1312
    assert count['other','member']==13867 and count['other','wall']==582
    assert len(table)==6009 and len(walls)==914
    print('PASS proper support',dict(count),flush=True)
    print('Table 2. Rows by support size, columns by exterior zero count')
    for i in range(8):print(i,*[grid[i,j]for j in range(5)],sum(grid[i,j]for j in range(5)))
    groups=defaultdict(list)
    for r in table:groups[r[2],r[5]].append(r)
    assert len(groups)==6006 and len({t[2] for t in table})==5963
    assert len({(w[0],w[1]) for w in walls})==778
    assert Counter(len(json.loads(w[3]))for w in walls)=={1:216,2:651,3:46,4:1}
    print('Minimal forbidden sets by size',*[sum(len(json.loads(w[3]))==i for w in walls)for i in range(1,5)])
    tests={23415:(1,5),28271:(1,5),162187:(0,1)}
    print('Table 3. Repeated (x,nu), component codes and lambda differences')
    for (x,v),pair in groups.items():
        if len(pair)==1:continue
        t,u=pair
        assert (t[3],u[3])==(0,30) and t[6]==u[6]
        delta=R.add(json.loads(t[4]),json.loads(u[4]),-1)
        indices=tests.pop(x)
        # Each row stores the image of a basis vector.
        theta=memoryview(matrix[x][1]).cast('b')
        assert all((sum(theta[8*j+i]for i in indices)-int(j in indices))%2==0 for j in range(8))
        assert sum(delta[i]for i in indices)%2==1
        print(x,t[3],u[3],t[6],delta,indices)
    assert not tests
    return table,walls
