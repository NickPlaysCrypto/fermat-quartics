"""Replay locally, with the current Python and SymPy. No network or search."""
import hashlib, json, platform, resource, subprocess, sys, time
from pathlib import Path
import sympy
if not __debug__:raise SystemExit("Run without -O")
root=Path(__file__).resolve().parent
def sha(path):
    return hashlib.sha256((root/path).read_bytes()).hexdigest()
inputs=['base.py','prep.py','lower.py','data.py','tangents.py','cross.py','real_places.py',
        'places.py','controls.py','verify.py']
inputs+=sorted(t.name for suffix in ['sol*.txt','witnesses*.json','extra*.json'] for t in root.glob(suffix))
hashes={t:sha(t) for t in inputs}
results=[]
for args in [['base.py'],['controls.py','3'],['controls.py','5']]:
    before=time.monotonic()
    proc=subprocess.run([sys.executable,'-B',*args],cwd=root,text=True,capture_output=True,timeout=60)
    if proc.returncode:
        print(proc.stdout+proc.stderr,file=sys.stderr)
        raise SystemExit(proc.returncode)
    results.append(dict(args=args,elapsed_seconds=round(time.monotonic()-before,4),output=proc.stdout.splitlines()))
assert all(sha(t)==s for t,s in hashes.items())
print(json.dumps(dict(python=platform.python_version(),sympy=sympy.__version__,system=platform.system(),
    machine=platform.machine(),child_maxrss=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
    arithmetic='all checks passed',results=results,sha256=hashes),indent=2))
