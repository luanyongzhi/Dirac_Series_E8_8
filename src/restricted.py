"""Read the recorded projections or regenerate them with the C++ kernels."""
from pathlib import Path
import csv,json,gzip,sys,subprocess,os,argparse
from census import seq,labels
D=Path(__file__).resolve().parent.parent/'evidence'

def rows(f):
    p=D/f
    with (gzip.open(p,'rt') if p.suffix=='.gz' else p.open())as s:
        yield from csv.DictReader(s)

def windows():
    a={}
    with gzip.open(D/'windows.gz','rt')as f:
        for l in f:
            kind,i,w,d,*t=l.split()
            key=kind,int(i)
            assert key not in a and len(t)==10
            a[key]=int(w),int(d),t
    return a

def signed(kind,raw):
    for r in rows('signs_'+kind+'85.csv.gz'):
        k=('F' if kind=='full' else 'P'),int(r['row'])
        w,d,t=raw.pop(k)
        h,x,a0,c0,j,y,a1,c1=map(int,[t[i] for i in (0,1,3,4,5,6,8,9)])
        assert (h,x,seq(t[2]))<(j,y,seq(t[7])) and (h,j)==(int(r['first_height']),int(r['second_height']))
        # Section 5.3. The ordinary and corrected characters of a unitary
        # module would be proportional. This test uses only standard coefficients.
        det=a0*c1-c0*a1
        assert det!=0, ('zero determinant',k)
        # At the first disagreement also check the recorded negative dimension.
        assert a0==1 and abs(c0)==1 and int(r['second_plus'])>=0
        assert a1-c0*c1==2*int(r['second_minus'])>0
        assert seq(r['first_weight'])!=seq(r['second_weight'])
        yield r,w,d,t,det

def run(exe,kind,limit):
    jobs=[];answers={}
    if kind=='lowest':
        lookup={(r['x'],r['component']):r for r in rows('lowest.csv.gz')}
        for i,r in enumerate(rows('full.csv.gz')):
            q=lookup.pop((r['x'],r['component']))
            assert int(q['Z'])==sum(1<<j for j,t in enumerate(seq(r['IC'])) if not t)
            answers[i]=sorted(json.loads(q['weights_E8']))
            jobs.append((255,0,0,i,r,0))
            if limit and len(jobs)==limit:break
    else:
        for r,w,d,t,_ in signed(kind,windows()):
            i=int(r['row'])
            assert i not in answers
            answers[i]=t+[r[n]for n in ('first_weight','second_weight','second_plus','second_minus')]
            jobs.append((int(r['J']),int(r['closed_flag']),w,i,r,d))
            if limit and len(jobs)==limit:break
    data=[]
    for j,b,w,i,r,d in sorted(jobs):
        data.append(' '.join(map(str,[i,r['x'],j,b,w,d,*seq(r['lambda']),*seq(r['twice_nu']),*seq(r['IC'])])))
    env={k:v for k,v in os.environ.items()if k in ('PATH','LANG','LD_LIBRARY_PATH','TMPDIR')}
    if kind=='full':env.update(BANDS='1',CENTER='1',COMPACT_STRIP='1',REVERSE='1')
    result=subprocess.run([exe.resolve(),D],input='\n'.join(data)+'\n',text=True,
                          stdout=subprocess.PIPE,check=True,env=env)
    lines=result.stdout.splitlines()
    assert lines.pop()=='END '+str(len(jobs))
    for line in lines:
        key,*fields=line.split()
        want=answers.pop(int(key))
        if kind=='lowest':fields=sorted(map(json.loads,fields))
        assert fields==want,(key,fields,want)
    assert not answers
    print('PASS',kind,len(jobs))
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('executable',type=Path)
    ap.add_argument('mode',choices=['lowest','proper','full'])
    ap.add_argument('--limit',type=int)
    a=ap.parse_args()
    if a.limit is not None and a.limit<=0:ap.error('limit must be positive')
    run(a.executable,a.mode,a.limit)
