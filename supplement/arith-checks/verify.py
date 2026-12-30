"""Run all referee checks and concrete negative controls without changing inputs."""
from pathlib import Path
import sys,platform,hashlib,json,resource,time
import audit,extra

def reject(fn):
    try:fn()
    except AssertionError:return True
    raise RuntimeError("Bad control accepted")

def bad_input_checks(a):
    audit.setup(a)
    p=audit.p
    _,forms,D,planes=audit.data(a)
    data=json.loads(audit.read(f'witnesses{p}.json'))
    bad=[]
    for q,y,w in data:
        r=next(t for t in audit.place_roots(q) if audit.name(q,t)==audit.name(q,y))
        pt=[[1,0],[0,0],[0,0],[0,0]]
        assert reject(lambda:audit.finite(q,r,[pt],forms,D,planes))
        bad.append(audit.name(q,y))
    read=audit.read
    cone=[]
    for j in range(2):
        fn=f'sol{p}_{j}.txt'
        u,v,w=audit.literal_eval(read(fn))
        ((x,y),z)=u
        fake=repr([((x+1,y),z),v,w])
        try:
            audit.read=lambda name:fake if name==fn else read(name)
            assert reject(lambda:audit.data(a))
        finally:
            audit.read=read
        cone.append(fn)
    return dict(rejected_nonsolutions=bad,rejected_altered_cones=cone)

def verify():
    start=time.monotonic()
    results=[audit.run(a) for a in [3,5]]
    additional=extra.extra()
    assert additional['match'] and additional['bit']==0
    assert [(t['p'],k) for t in results for k,w in t['finite'].items() if not w['match']]==[(4177,'13.2')]
    controls=[bad_input_checks(a) for a in [3,5]]
    assert all(hashlib.sha256((audit.root/f).read_bytes()).hexdigest()==v for f,v in audit.files.items())
    hashes={name:hashlib.sha256((Path(__file__).parent/name).read_bytes()).hexdigest()
            for name in ['verify.py','audit.py','extra.py']}
    return dict(results=results,supplement_13_2=additional,controls=controls,
                python=sys.version.split()[0],platform=platform.system(),machine=platform.machine(),
                files=audit.files,code=hashes,seconds=round(time.monotonic()-start,4),
                maxrss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
if __name__=='__main__':print(json.dumps(verify(),indent=2))
