"""Rational endpoint certificate for 190ar. No independent geometry is asserted."""
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
from math import isqrt

if not __debug__:
    raise RuntimeError("Assertions required")
u171 = run_path(str(Path(__file__).with_name("171_check.py")))
log, sawin = u171["log"], u171["sawin"]


def model(r, x, y):
    s, t = 1+x, 1+y
    F, G = 1+x*r/s, 1+y*r/t
    A, B = s*F, t*G
    D = 1-x*y*r*r/(s*t)
    delta = 1-(x/s+y/t+x*y/(s*t))*r**2 - 2*x*y*r**3/(s*t)
    assert 0 < D < 1 and 0 < r < 1 and delta > 0
    Xi = G/D
    H, C = A*B/(r*D), A/r
    return H, C, D, Xi, r*F*G/delta


def verify(p, q, u, pars, cap):
    assert 0 < u < Q(48, 100) and u > Q(331, 1000)
    assert u+Q(1, p) < cap < Q(1, 2)
    r, x, y = map(Q, pars)
    H, C, D, Xi, T = model(r, x, y)
    M = x*Xi
    assert 0 < y < 1 < x*y and 1 < M < C*D
    sig = Q(1, 2)*log(q)
    H0, _, _, _, T0 = model(Q(1, 2), Q(1), Q(1))
    assert T0 > 1
    low = sig-log(H0)-Q(1, p)*(sig+log(T0))
    high = lambda z: (1-z)*(sig-Q(1, p-1)*log(M)) + (1-u)*log(x*y)-log(H)+z*log(C/D)
    report = [sawin(q, u, u), low, high(0), high(cap)]
    print(q, "Sawin, low, high left, high right (floor x 1e9)",
          *(v.floor() for v in report))
    print("M/(C D) < ", 1+int(10**6*M/(C*D)), "/ 1000000")
    assert min(v.a for v in report) > 0


def integer_check():
    # Check both reductions across a range of characteristic-sensitive boundaries.
    count = 0
    for p in (3, 5, 7, 19, 331):
        for n in list(range(6, 66)) + [p+5, 2*p+3, 3*p+9]:
            for j in range(5+n//p, 1+n//2):
                for t in sorted({1, 2, max(1, n//5), max(1, n-j+1)}):
                    if j-1 > n-t:
                        continue
                    f = (n-t)//p
                    e = (p*(j-4-f)+1)//(p-1)
                    jp = j-1-e
                    assert 0 <= e <= n-t-3
                    assert jp == 3+f-(1+e)//p and 3 <= jp <= n-t-e
                    assert (p-1)*(jp-1) <= n-j-t+4*p
                    assert e >= j-4-f
                    for extra in (0, n-t-e-jp):
                        s = jp-1+extra
                        D0 = n-t-e-s
                        assert D0 == n-t-j+2-extra and D0 >= 1
                        assert min(j, D0) >= j-t-extra
                    count += 1
    print("integer boundary checks", count)


if __name__ == "__main__":
    assert all(331%d for d in range(2, 1+isqrt(331)))
    verify(331, 331, Q(".42833"), (".6453", "5.502", ".6352"), Q(".433"))
    integer_check()

