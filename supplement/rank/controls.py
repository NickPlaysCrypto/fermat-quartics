"""Alter the polars independently. Recompute local compatibility and every symbol."""
import cross as c
from itertools import product
import json
from pathlib import Path
if not __debug__:raise SystemExit("Assertions required")
c.dyadic_check()
main={4177:['2.9','19.4','4177.0'],4721:['5.4','5.1','131.23','131.108','4721.0']}
print('p',c.p,'S',sorted(c.needed()))
good,n,total=c.compute()
assert good[16]==main[c.p] and len(good)==8 and all(len(z)%2 for z in good.values())
print('finite places',n,'witnesses',total,'compatible masks',good)
def must_reject(func):
    try:func()
    except AssertionError:return
    raise RuntimeError("Mutation was accepted")
for j,k in product(range(2),[1,2]):
    old=c.cones[j]
    row=c.solutions[j][k]
    try:
        c.solutions[j][k]=[-x for x in row]
        c.cones[j]=c.make(j)
        alt,_,_=c.compute()
        assert 16 in alt and all(len(t)%2==1 for t in alt.values())
        print('alternate plane',j,k,alt[16])
    finally:
        c.solutions[j][k]=row
        c.cones[j]=old
    row[0]+=1
    try:must_reject(lambda:c.make(j))
    finally:row[0]-=1
for q,r,P in json.loads(Path(f'witnesses{c.p}.json').read_text()):
    locs=c.places(q,r)
    must_reject(lambda:c.certify([(0,0)]*4,locs))
    must_reject(lambda:c.certify([(1,0),(0,0),(0,0),(0,0)],locs))
print("Rejected damaged cone solutions and invalid local points")
