"""Exact rational inequalities for 249, including the 331 removal.

No point samples stand in for the geometric or analytic hypotheses.
"""
from fractions import Fraction as F
from math import isqrt

if not __debug__:
    raise RuntimeError("Assertions required")


def log_interval(q):
    # log q = 2*atanh((q-1)/(q+1)); range reduction by exact powers of 2
    q = F(q)
    assert q > 0
    i = 0
    while q >= 2:
        q /= 2
        i += 1
    while q < 1:
        q *= 2
        i -= 1

    def series(y):
        z = (y-1)/(y+1)
        assert 0 <= z <= F(1, 3)
        lo = 2*sum(z**j/j for j in range(1, 50, 2))
        return lo, lo+2*z**51/(51*(1-z*z))

    a, b = series(q)
    c, d = series(F(2))
    return a+min(i*c, i*d), b+max(i*c, i*d)


def lower(pairs):
    return sum(min(k*lo, k*hi) for k, y in pairs
               for lo, hi in [log_interval(y)])


def check(q, p, u, v, par, w=None):
    r, x, y = map(F, par)
    xi, eta = x/(1+x), y/(1+y)
    C, B = (1+x*(1+r))/r, 1+y*(1+r)
    D = 1-xi*eta*r*r
    W = x*(1+eta*r)/D
    assert 0 < r < 1 and 0 < y < 1 < x*y
    assert 1-(xi+eta+xi*eta)*r**2-2*xi*eta*r**3 > 0
    assert 1 < W < C*D and u+F(1,p) < F(1,2)
    zmax = u+(1-u)/p
    small = lower([(F(p-1,2*p), q), (-1,F(40,3)), (-F(1,p), F(5,4))])
    high = []
    for z in (F(0), zmax):
        delta = z if w is None else 1-w
        high.append(lower([((1-z)/2, q), (-(1-z)/(p-1),W),
                           (z-1,C), (1-u,x), (1-v,y), (-1,B), (1-delta,D)]))
    assert min(small, *high)>0
    print(q, "low, high(0), high(tau), scaled floors / 1e9:",
          *[int(v*10**9) for v in [small]+high])


def pending():
    values = set()
    for p in range(5, 331):
        if any(p % j == 0 for j in range(2, isqrt(p)+1)):
            continue
        q = p
        while q < 389:
            values.add(q)
            q *= p
    assert len(values) == 72
    assert all(x in values for x in (5,7,239,241,251,289,343,361))
    print(len(values), sorted(values))
    return sorted(values)


if __name__=="__main__":
    u = F(3,7)
    check(331,331,u,u,(".6466","5.515",".6347"))
    check(239,239,u,u,(".685","5.64",".73"),F(1,50))
    alpha = F(18,290)
    u = (3-6*alpha)/(7-12*alpha)
    v = u+alpha*(1-2*u)
    assert u > max(F(3,8), (9-8*alpha)/(22-16*alpha))
    check(289,17,u,v,(".692","5.49",".699"),F(1,100))
    pending()
