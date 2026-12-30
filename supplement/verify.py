"""Offline arithmetic for the three quartics. No network or external CAS."""
from pathlib import Path
import hashlib,json,sys,subprocess,time,os
if not __debug__:
    raise SystemExit('Enable Python assertions.')
import sympy,mpmath
root=Path(__file__).resolve().parent

def run(*args, stdin=None):
    out=subprocess.run([sys.executable,'-B',*args], cwd=root, text=True,
                       input=stdin,stdout=subprocess.PIPE,check=True)
    return out.stdout

def integrity():
    for row in (root/'SHA256SUMS').read_text().splitlines():
        digest,name=row.split('  ',1)
        if hashlib.sha256((root/name).read_bytes()).hexdigest()!=digest:
            raise ValueError(name)

def join(arith, cross):
    p = arith['p']
    assert p == cross['p']
    expected_count, forward = {4177: (368, 'R1'), 4721: (420, '2.25')}[p]
    summary = arith['summary']
    assert summary['count'] == expected_count
    assert summary['lower'] == [[forward], ['R-1']]
    pred = cross['twice_local_invariants']
    actual = {(k+'.0' if k == str(p) else k): t['bit']
              for k, t in (arith['finite'] | arith['real']).items()}
    assert pred == actual and sum(actual.values()) % 2 == 1
    print('p =', p, summary)
    for place, trials in cross['trials'].items():
        t = arith['finite'][place]
        direct = [sum(h for (i, _, _), h in zip(t['factors'], t['sample_bits'], strict=True)
                      if i == j) % 2 for j in range(2)]
        assert len(trials) == 2
        for j, (x, y) in enumerate(trials):
            assert x['gamma'] != y['gamma']
            assert direct[j] == x['bit'] == y['bit']
        print(place, 'twice dyadic orbit invariants', direct)


if __name__=='__main__':
    integrity()
    print('Three quartics | Python',sys.version.split()[0], 'SymPy',sympy.__version__,'mpmath',mpmath.__version__,flush=True)
    t=time.monotonic()
    old=subprocess.check_output(['sh','run_checks.sh',sys.executable],cwd=root/'previous',text=True)
    assert 'All eight programs and the assertion guard tests passed' in old
    print('881 | original release and supplementary tests passed.',flush=True)
    print(run('family.py').strip())
    original=json.loads(run('rank/verify.py'))
    assert original['arithmetic']=='all checks passed'
    for f in ['descent','chabauty']:
        print(run('cover/'+f+'.py').strip())
    geom=run('geo-checks/planes.py')
    assert geom.count('section rank 1, residual binary rank 2, relative norm OK, altered plane rejected')==8
    cover=run('cover-checks/check.py')
    assert all(f'p={p} passed' in cover for p in [4177,4721])
    raw=run('arith-checks/verify.py')
    direct=json.loads(raw)
    for case,ab in zip(direct['results'],['3','5'],strict=True):
        p=int(ab)**4+8**4
        assert case['p']==p
        ratios=json.loads(run('matches.py',ab,stdin=raw))
        assert len(ratios)=={4177:13,4721:15}[p]
        join(case,json.loads(run('reciprocity.py',ab)))
    integrity()
    print('All three arithmetic replays passed in %.2f seconds.' % (time.monotonic()-t))
    print('See the paper for the geometric arguments and the proof for all denominators.')
