"""Independent 361 test using 249.2, exact cap and entropy in 92."""
from fractions import Fraction as F
from runpy import run_path
from pathlib import Path

lower = run_path(str(Path(__file__).with_name('249_check.py')))['lower']
if not __debug__:
    raise RuntimeError("assertions required")
p, q, u = 19, 361, F('0.41723')
a = F(20,362)
v = u+a*(1-2*u)
zmax = u+(1-u)/p
assert 2*u+v>1 and v>u and u+F(1,p)<F(1,2)
assert F(2,5)<zmax<F(9,20)

def neg_entropy(x, y):
    return [(-x,x), (y,y), (x-y,x-y)]

entries = {
    "Sawin": lower([(v/2,q)]+neg_entropy(1-v,u)+neg_entropy(2-v,v)),
    "low": lower([(F(9,19),q),(-1,F(40,3)),(-F(1,19),F(5,4))])
}
# In 249.2 one has D raised to at least n * min(3/5, 1-z).
# Test each piece only on its own endpoints.
for r, x, y, ends in [
    (F(".61215"),F("5.239"),F(".63968"),[0,F(2,5)]),
    (F(".66"),F(7),F(".66"),[F(2,5),zmax])
]:
    xi, eta = x/(x+1), y/(1+y)
    C, B = (1+x)/r+x, 1+(1+r)*y
    D = 1-xi*eta*r*r
    W = x*(1+eta*r)/D
    assert 0 < r < 1 and 0 < y < 1 < x*y and 1 < W < C*D
    assert (xi+eta+xi*eta)*r*r+2*xi*eta*r**3 < 1
    for z in map(F,ends):
        delta = min(F(3,5),1-z)
        entries[(r,z)] = lower([((1-z)/2,q),(-(1-z)/(p-1),W),
            (z-1,C),(1-u,x),(1-v,y),(-1,B),(1-delta,D)])
for name, value in entries.items():
    print(name,int(value*10**9))
    assert value>0
