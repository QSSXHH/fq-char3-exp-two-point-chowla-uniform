"""Exact affine checks for Sections 6 and 13, Python 3 standard library.
These tests establish the stated region inclusions, not the row estimates.
Run without -O, which would disable the assertions.
"""
from fractions import Fraction as F
from itertools import combinations

if not __debug__:
    raise RuntimeError("Use Python without -O.")

# A constraint (a,b,c) means a*v+b*w+c >= 0.
def vertices(constraints):
    result = set()
    for (a, b, c), (d, e, f) in combinations(constraints, 2):
        det = a*e-b*d
        if det:
            v, w = F(b*f-e*c, det), F(d*c-a*f, det)
            if all(A*v+B*w+C >= 0 for A, B, C in constraints):
                result.add((v,w))
    assert len(result) >= 3
    return result

def extrema(points, forms):
    return tuple(min(g(v,w) for v,w in points) for g in forms)

lo, hi, cut = F(10,27), F(11,20), F(17,50)
square = [(1,-1,0), (0,1,-lo), (-1,0,hi)]
split = F(1,486)
single = vertices(square+[(-5,1,2-split)])
reflected = vertices(square+[(5,-1,split-2)])
G = lambda v,w: 2-5*v+w
m = lambda v,w: 1-v-w
delta = lambda v,w: v-w
conditions = [G,m,lambda v,w: F(1,2)-v]
sg = extrema(single,conditions)
assert sg[0] >= split and sg[1] >= split/2 and sg[2] >= split/4
for v,w in single:
    assert 2*m(v,w)-3*delta(v,w) == G(v,w)
gaps = [lambda v,w: (1-v)-3*m(v,w),
        lambda v,w: (1-w)-4*m(v,w),
        lambda v,w: 4*(1-w)-3*(1-v)-6*m(v,w),
        lambda v,w: 3*(1-v)-2*(1-w)]
rg = extrema(reflected,gaps)
assert min(rg) == F(1,270)
corners = vertices([(1,0,-F(1,2)),(-1,0,hi),(0,1,-cut),(0,-1,lo)])
cg = extrema(corners,gaps)
assert cg == (F(1,50),F(1,50),F(9,50),F(3,100))
for label, values in [('Single',sg), ('Reflection',rg), ('Low rectangle',cg)]:
    print(label, *values)
for d, lower, upper in [(F(61,200),0,cut),(F(41,162),cut,lo)]:
    assert 4*d>1 and 3*d<1+lower and d+2*upper<1
assert 1-2*F(61,200) < F(79,200) < F(2,5)
assert 5*lo < 2
# The margins in the sparse regime are affine in Delta/m.
for x in [F(49,100),F(2,3)]:
    d = (2-3*x)/30
    a, ell = F(1,2)-d, x-F(1,2)+2*d
    S = d+2*a
    assert a+ell-x == 1-S == d
    assert a-3*ell == 23*d and S-6*ell == 47*d
    assert x-2*ell == F(1,3)+6*d and ell>d
print("All inclusion checks passed.")

# Every type surviving either least-factor threshold has length <= 3.
def low_types(n):
    for size in (1,2,3):
        for cuts in combinations(range(1,n),size-1):
            parts = tuple(b-a for a,b in zip((0,)+cuts,cuts+(n,)))
            if parts == tuple(sorted(parts)) and 162*parts[0] >= 41*n:
                yield parts

checked = first_edge = second_edge = 0
for n in (162,200,324,400):
    for parts in low_types(n):
        prime = int(len(parts)==1)
        mu = (-1)**len(parts)
        B1 = twice_T = 0
        for size in range(len(parts)+1):
            for subset in combinations(parts,size):
                s = sum(subset)
                if 0 < 200*s <= 79*n:
                    B1 += (-1)**size
                if 2*s <= n:
                    twice_T += (-1)**size * (1 if 2*s == n else 2)
        if 200*parts[0] >= 61*n:
            assert 6*prime == (1-mu)*(3+B1)
        assert 6*prime == twice_T+2-2*mu
        first_edge += int(200*parts[0] == 61*n)
        second_edge += int(162*parts[0] == 41*n)
        checked += 1
assert first_edge and second_edge
print("Low types checked, exact first and second boundaries:", checked,first_edge,second_edge)
