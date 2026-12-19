"""Independent certificate for the field ranges in 171. Python >= 3.9.

Exact Fractions. Natural logs use 40 terms of the odd atanh series after
binary normalization, with a rational geometric tail. No other local scripts.
This only checks finite algebra, constants and field enumeration.
"""
from dataclasses import dataclass
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import isqrt, comb, factorial, prod

if not __debug__:
    raise RuntimeError("Do not use -O")

ONE, HALF = Q(1), Q(1, 2)


@dataclass(frozen=True)
class Interval:
    a: Q
    b: Q

    def __add__(self, other):
        return Interval(self.a + other.a, self.b + other.b)

    def __sub__(self, other):
        return Interval(self.a - other.b, self.b - other.a)

    def __rmul__(self, k):
        x, y = k * self.a, k * self.b
        return Interval(min(x, y), max(x, y))

    def floor(self, scale=10**9):
        assert 0 <= self.b - self.a < Q(1, 10**32)
        assert (scale * self.a) // 1 == (scale * self.b) // 1
        return (scale * self.a) // 1


def base_log(x):
    assert 1 <= x <= 2
    t = (x-1)/(x+1)
    assert 0 <= t <= Q(1, 3)
    val = 2*sum(t**(2*i+1)/(2*i+1) for i in range(40))
    err = 2*t**81/(81*(1-t*t))
    # Keep numerators and denominators short after outward rounding.
    unit = 10**40
    return Interval(Q((val*unit)//1, unit), Q(((val+err)*unit)//1+1, unit))


LOG2 = base_log(Q(2))


@lru_cache(None)
def log(x):
    assert isinstance(x, (int, Q)) and x > 0
    x, p = Q(x), 0
    while x < 1:
        x *= 2
        p -= 1
    while x >= 2:
        x /= 2
        p += 1
    return p*LOG2 + base_log(x)


def entropy(x, y):
    assert 0 < y < x
    return x*log(x) - y*log(y) - (x-y)*log(x-y)


def sawin(q, u, v):
    return (v/2)*log(q) - entropy(2-v, v) - entropy(1-v, u)


def vertices(f, c_low, c_high):
    """Intersect every triple of boundary planes in (a,c,delta)."""
    planes = [(1, 0, 0, f), (-1, 1, 0, 0), (0, -1, 0, -c_low),
              (0, 1, 0, c_high), (0, 0, -1, 0), (-1, 1, 1, 0),
              (0, -1, 2, 0)]
    out = set()
    for triple in combinations(planes, 3):
        A = [list(map(Q, row)) for row in triple]
        for i in range(3):
            pivot = next((j for j in range(i, 3) if A[j][i]), None)
            if pivot is None:
                break
            A[i], A[pivot] = A[pivot], A[i]
            A[i] = [x/A[i][i] for x in A[i]]
            for j in range(3):
                if i != j:
                    A[j] = [x - A[j][i]*y for x, y in zip(A[j], A[i])]
        else:
            a, c, d = (row[-1] for row in A)
            if all(u*a+v*c+w*d <= y for u, v, w, y in planes):
                out.add((a, c, d))
    return sorted(out)


def polynomial(degrees, radii):
    # coefficient residue: sum a_i t_i/(1+t_i) divided by 1 minus that sum
    assert all(0 < t <= 1 for t in radii)
    h = sum(a*t/(1+t) for a, t in zip(degrees, radii))
    assert 0 < h < 1
    return h/(1-h)


def geo(q, p, l, f, inputs, mode):
    l, f = Q(l), Q(f)
    s = HALF*log(q)
    assert HALF < f < 1-Q(1, p)
    H, R = 33, Q(9, 7)
    z = f*l/(2*(1+l-f*l))
    assert q*z*z > 1 and R*R < H and H*R*R < q
    margins = []
    growth = []

    def row(cost, beta):
        assert cost.a > 0 and beta.a > 0
        assert (s-beta-log(3)).a > 0
        growth.append((beta.floor(), (s-beta-log(3)).floor()))
        m = (l*beta-cost).floor()
        assert m > 0
        return m

    g = log(1+2*z)
    h = log(1+Q(1, H))
    margins += [row(g, f*(s+log(z))-g),
                row(h+HALF*log(1+1/(H*R)), h+HALF*(s-HALF*log(H)-log(R)))]
    v = (1-l)/2
    assert 3*v > 1 and v > Q(".384")
    margins += [sawin(q, v, v).floor()]
    assert margins[-1] > 0
    c_low = HALF
    for data in inputs:
        c_high = Q(data[0]) if data[0] else f
        assert c_low < c_high <= f
        points = vertices(f, c_low, c_high)
        values = []
        if mode == 'K':
            w, u, v, t = map(Q, data[1:])
            P = polynomial([2, 1], [w, u])
            Q0 = polynomial([4, 2, 1], [w, u, v])
            B = polynomial([1, 1, 1], [w, u, t])
            assert P > max(w, u) and Q0 > max(w, u, v) and B > t
            # Verify all cross terms of AG29 (2.5) at the working radii.
            assert (1+P)*(1-w-2*w*u) == (1+w)*(1+u)
            assert (1+Q0)*(1-3*w-u-5*w*u-4*w*v-2*u*v-6*w*u*v) == (1+w)*(1+u)*(1+v)
            assert (1+B)*(1-w*u-w*t-u*t-2*w*u*t) == (1+w)*(1+u)*(1+t)
            for a, c, d in points:
                beta = a*s + d*log(w) + (c-2*d)*log(u)
                beta = beta - (1-a)*log(P) - (2*c-1)*log(v) - (2*d)*log(B/t)
                values.append((row(log(Q0/v), beta), (a, c, d)))
        else:
            u, v, t = map(Q, data[1:])
            Q0 = polynomial([2, 1], [u, v])
            B = polynomial([1, 1], [u, t])
            assert Q0 > max(u, v) and B > t
            pts = [(a, c, d) for a, c, d in points if not d]
            assert len(pts) == 3
            for a, c, d in pts:
                cost = log(Q0/v)
                beta = a*s + (a+c-1)*log(u) - (2*c-1)*log(v)
                if mode == 'U':
                    beta = beta - (2*c)*log(B/t)
                else:
                    assert mode in ('S', 'D')
                    if mode == 'S':
                        assert t == v
                    cost = cost+HALF*log(1+(u/Q0)**2/(B/t)**4)
                    beta = beta - (3*c)*log(B/t)
                values.append((row(cost, beta), (a, c, d)))
        print(mode, q, len(values), "vertices", [x[0] for x in values],
              "minimum at", tuple(map(str, min(values)[1])))
        margins.append(min(values)[0])
        c_low = c_high
    assert c_low == f
    print(" q G I Sawin min-per-cell x1e9", q, *margins)
    print(" beta min,max(lower floors),Gysin slack x1e9",
          min(i for i, j in growth), max(i for i, j in growth), min(j for i, j in growth))
    return margins


def old_rows():
    s1 = geo(827, 29, ".2298", ".924", [("", ".0036", ".054", ".054")], 'S')
    assert s1 == [231728, 121546958, 47966, 65787]
    d0 = geo(773, 773, ".22326", ".9747", [("", ".00605", ".075", ".988")], 'D')
    assert d0 == [38501, 113137754, 46941, 62836]
    u2 = geo(769, 769, ".22250", ".9856", [("", ".00681", ".08035", ".98655")], 'U')
    assert u2 == [1482895, 112322761, 565934, 1601954]
    k1 = geo(761, 761, ".22160", ".99",
             [("", ".000144", ".0116", ".109", ".975")], 'K')
    assert k1 == [611461, 111121202, 343017, 213614]
    k2 = geo(751, 751, ".22044", ".9985",
             [("21/25", ".000097", ".00946", ".1048", ".978"),
              ("", ".000052", ".007", ".0782", ".986")], 'K')
    assert k2 == [189250, 109593300, 104909, 283346, 481469]


def toric_rows(q, ell, strength, radius, du="0"):
    p = q
    v, b, du = map(Q, [radius, ell, du])
    assert 0 < v < Q(1, 3)
    s = HALF*log(q)
    B, X = 1/(1-2*v), v/(1-2*v)
    R, F = (1-2*v)/(1-v)**2, v*(1-2*v)/(1-2*v**2)
    assert 0 < R < 1 and B*R*(1-v) >= 1 and B*F/v > 1
    assert 0 < X < 1 and X*X*q > 1 and (X*F)**2*q < 1
    L = (1+v)/(1-v)
    Dstar = (1+X)*L
    D = (L-1)/(2*Dstar)
    assert Dstar == B+X and D/(1-X*D) == F and L/B/(1-v*v) == R
    for power in (2, 4, 8, 16, 32):
        y = (1+v)*v**(power-1)/(1+v**power)
        A = Dstar-X*y
        assert A/y == B**power/X**(power-1)
        assert Dstar/A == 1+v**power
    w = s+log(X)
    if strength == "jets":
        rho = Q(1, p*(p-1))*w
    else:
        f = Q(strength)
        assert HALF < f < 1-Q(1,p)
        w, rho = f*w, 0*w
    C = log(B*R)+rho
    gamma = w-log(B)-rho
    beta = gamma+log(R)
    H, W = 33, Q(9, 7)
    assert W**2 < H and H*W**2 < q
    CI = log(1+Q(1,H))+HALF*log(1+1/(H*W))
    BI = log(1+Q(1,H))+HALF*(s-HALF*log(H)-log(W))
    u = (1-b-du)/2
    z = u+du
    assert Q(".384") < u <= z < Q(".42") and 2*u+z > 1
    # If not diagonal, the strip up to z is covered by 34 section 4.
    assert 1-2*z-(p-1)*du > 0
    assert min(C.a, beta.a, CI.a, BI.a)>0
    margins = [b*beta-C, b*BI-CI, sawin(q,u,z), s-log(3)-gamma, s-log(3)-BI]
    assert min(vv.a for vv in margins) > Q(3, 10**5)
    slack = Q(1,10**4)
    # Direction loss < slack*n and small gcd loss in 92.
    assert (margins[0]+slack*log(R)).a > Q(3,10**5)
    assert 1-2*Q(".331")+slack < Q(".34")
    assert 1-Q(".34")-2*slack > Q(".34")
    print("toric q", q, strength, "beta C gamma x1e9", *(v.floor() for v in (beta,C,gamma)))
    print("  main I Sawin Gysin Gysin-I x1e9", *(v.floor() for v in margins))
    return [v.floor() for v in margins]


def multinomial(t):
    return factorial(sum(t))//prod(factorial(i) for i in t)


def mv_test():
    count = 0
    for k in range(1, 6):
        for g in range(5):
            for dims in (1,2,3):
                powers = [2**(j+1) for j in range(dims)]
                for R in product(range(k+1),repeat=dims):
                    left = 0
                    for r in product(*(range(j+1) for j in R)):
                        if sum(r) > k:
                            continue
                        delta = [a-b for a,b in zip(R,r)]
                        q_term = multinomial([k-sum(r), *r])*prod(a**b for a,b in zip(powers,r))
                        left += q_term*multinomial([g+sum(r),*delta])*prod(a**b for a,b in zip(powers,delta))
                    right = multinomial([k+g,*R])*prod(a**b for a,b in zip(powers,R))
                    assert left == right
                    count += 1
    print("mixed volume convolution (171.5):",count)


def euler_test():
    # At each x-degree, compare the sum over coordinate strata with
    # D_*^r L^k B_*^g / (1+x) by expanding B_* = L + x*(L-1).
    count = 0
    for k in range(1,6):
        for g in range(7):
            for r in range(2*k+1):
                for d in range(g+r):
                    def coeff(p,h):
                        return comb(p,h) if 0<=h<=p else 0
                    left = sum((-1)**a*comb(g,a)*coeff(g-a+r-1,d-a)*Q(7,3)**(g-a+k+r)
                               for a in range(g+1))
                    right = 0
                    for i in range(g+1):
                        for j in range(min(d-i,r)+1):
                            right += ((-1)**(d-i-j)*comb(g,i)*comb(r,j)
                                      *Q(7,3)**(k+r+g-i)*Q(4,3)**i)
                    assert left == right
                    count += 1
    print("Euler alternating sum (171.6):", count)


def field_orders():
    fields = {}
    for p in range(5, 1277):
        if any(p % d == 0 for d in range(2, isqrt(p)+1)):
            continue
        q = p
        while q < 1277:
            fields[q] = p
            q *= p
    assert len(fields) == 215
    assert sorted(q for q in fields if 751 <= q < 827) == [
        751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823]
    assert all(q == p for q, p in fields.items() if 751 <= q < 827)
    assert all(p >= 29 for q, p in fields.items() if 827 <= q < 1087)
    assert sorted(q for q in fields if 719 <= q < 751) == [719,727,733,739,743]
    assert all(q == p for q, p in fields.items() if 719 <= q < 827)
    for lower, count in [(773, 143), (769, 142), (761, 141), (751, 139), (727,135), (719,134)]:
        left = [q for q in sorted(fields) if q < lower and q != 625]
        ext = [q for q in left if fields[q] != q]
        assert len(left) == count
        assert ext == [25, 49, 121, 125, 169, 289, 343, 361, 529]
        print("below", lower, "except 625:", len(left), len(left)-len(ext), "prime", ext)
    print("remaining primes:", [q for q in left if fields[q] == q])


if __name__ == "__main__":
    old_rows()
    mv_test()
    euler_test()
    toric_rows(727, ".217", ".997", ".09550")
    toric_rows(719, ".21648", ".9986", ".09533", ".000297")
    toric_rows(719, ".21622", "jets", ".09538")
    field_orders()
