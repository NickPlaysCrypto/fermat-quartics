"""Cross-check the referee's explicit finite ratios in the original embeddings."""
import json
import os
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Assertions required")
here = Path(__file__).resolve().parent
folder = here / 'rank'
os.chdir(folder)
sys.path.insert(0, str(folder))
from tangents import cones, p, v, mul
from places import places, certify

report = json.load(sys.stdin)
direct = next(row for row in report['results'] if row['p'] == p)
matches = {}
for q, r, points in json.loads(Path(f'witnesses{p}.json').read_text()):
    label = str(p) if r is None else f'{q}.{r%(256 if q == 2 else q)}'
    row = direct['finite'][label]
    if row['match'] is None:
        assert (p, label) == (4177, '13.2')
        row = report['supplement_13_2']
        assert points[0] == row['points'][0]
        points = row['points']
    pair = row['match']['indices']
    scalar = tuple(row['match']['scalar'])
    ls = places(q, r)
    table = [certify(list(map(tuple, pt)), ls) for pt in points]
    bits = [0] * len(points)
    for i, l in enumerate(ls):
        alpha = tuple(mul(x, v if l.j == 0 else 1) for x in cones[l.j][2])
        a = l.cls(l.ext(alpha))
        ratio = l.times(table[pair[0]][i], table[pair[1]][i])
        assert a == l.times(l.cls(l.base(scalar)), ratio)
        for j, t in enumerate(table):
            bits[j] ^= l.bit(a, t[i])
    assert set(bits) == {row['bit']}
    matches[label] = [pair, scalar, row['bit']]
assert set(matches) == set(direct['finite'])
print(json.dumps(matches))
