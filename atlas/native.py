"""Repeat one recorded Atlas computation and compare its output."""
import hashlib,argparse,csv,gzip,json,sys,subprocess
from pathlib import Path
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
sys.path.insert(0,str(ROOT/'src'))
from census import seq
from restricted import rows
import levi
if not __debug__:raise SystemExit("Assertions required")
ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('atlas',type=Path)
ap.add_argument('scripts',type=Path)
ap.add_argument('mode',choices=['index','levi'])
ap.add_argument('number',help='FS case, levi.csv row identifier or all for levi')
args=ap.parse_args()
i='all' if args.number=='all' and args.mode=='levi' else int(args.number)
def one(it):
    a,=it
    return a
def vec(v):return json.dumps(list(v),separators=(',',':'))
def run(s):
    p=subprocess.run([str(args.atlas.resolve()),'--no-prompt','--path='+str(args.scripts.resolve())],
                     input=s,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    print(p.stdout,end='')
    assert not any(k in p.stdout.lower() for k in ('evaluation aborted','program error:','syntax error','bad_alloc','runtime error:','type error:'))
    p.check_returncode()
    return p.stdout.splitlines()
if args.mode=='index':
    with (ROOT/'FS279.csv').open()as f:
        r=one(r for r in csv.DictReader(f)if int(r['case'])==i and r['witness']=='index')
    source=(HERE/'index.at').read_text()
    pre=f"""set e8_run_i={i}
set line_id={r['Miller_line']}
set e8_run_p=parameter(G0,{r['x']},{r['lambda']}/1,{r['twice_nu']}/2)
"""
    out=run(source.replace('prints("E8BEGIN',pre+'prints("E8BEGIN'))
    assert f"E8BEGIN|{i}|{r['Miller_line']}|{r['x']}" in out
    terms=[s.split('|')for s in out if s.startswith('E8TERM|')]
    assert f'E8END|{i}|{len(terms)}' in out
    assert one(int(t[1])for t in terms if seq(t[2])==seq(r['gamma']))==int(r['coefficient'])!=0
else:
    def key(r):return tuple(r[k] for k in ('x','component','Z'))
    records=[r for r in rows('levi.csv.gz') if i=='all' or int(r['row'])==i]
    assert len(records)==(3853 if i=='all' else 1)
    wanted={key(r) for r in records}
    anchors={}
    for a in rows('proper.csv.gz'):
        if key(a) in wanted:
            assert key(a) not in anchors
            anchors[key(a)]=a
    cmds=[(HERE/'branch.at').read_text()]
    for r in records:
        s=int(r['J'])
        a=anchors[key(r)]
        assert a['S']==r['J'] and a['A']==a['Z']
        vs=','.join(vec(seq(a[t]))for t in ['IC','lambda','twice_nu'])
        cmds.append(f"""set mm78=[int]:{vec(levi.flags[s])}
verify78({r['row']},{r['x']},{vec(levi.idx(s))},mm78,{vs},{r['height']})""")
    out=run('\n'.join(cmds+['prints("ALL78")','quit','']))
    lines=iter(t.replace(' ','').split('|') for t in out if t.startswith(('HEAD|','PURE|','K|','MIXED|','NOTHERMITIAN|','READY|','ALL78')))
    for r in records:
        a,b=next(lines),next(lines)
        assert a[:3]==['HEAD',r['row'],r['x']] and b[:2]==['PURE',r['row']]
        terms=[next(lines) for _ in range(int(b[2]))]
        for tag,n,mu,h,j,k,m in terms:
            assert tag=='K' and n==r['row'] and int(h)<=int(r['height'])
            assert int(j)+int(k)==int(m)>0
        assert next(lines)[:2]==['READY',r['row']]
        assert sorted(json.loads(v[2])for v in terms)==sorted(json.loads(r['compact_types']))
        raw=json.dumps([a,b]+sorted(terms),separators=(',',':')).encode()
        assert hashlib.sha256(raw).hexdigest()==r['branch_sha256'],r['row']
    assert next(lines)==['ALL78'] and next(lines,None) is None
print('PASS',args.mode,i)
