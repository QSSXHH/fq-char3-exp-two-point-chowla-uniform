"""Independent rational enclosures for 107.  Run with Python 3.9+, no dependencies.

No numerical log calls. We enclose the Taylor sum for -log(1-t), 0 <= t <= 1/2,
term by term between consecutive binary rationals. Cohomological and sieve
inputs remain separate hypotheses, as described in 107_中域复核.md.
"""
from dataclasses import dataclass
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import comb, isqrt

if not __debug__:
    raise RuntimeError("Run without -O so the verification is active.")

HALF = Q(1, 2)
UNIT = 1 << 128
NANO = 10**9


@dataclass(frozen=True)
class Box:
    lo: Q
    hi: Q

    def __add__(self, other):
        return Box(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other):
        return Box(self.lo - other.hi, self.hi - other.lo)

    def __rmul__(self, scalar):
        x, y = scalar * self.lo, scalar * self.hi
        return Box(min(x, y), max(x, y))

    def nanofloor(self):
        a, b = (self.lo * NANO) // 1, (self.hi * NANO) // 1
        assert a == b and self.hi - self.lo < Q(1, 10**30)
        return a


def small_log(x):
    assert 1 <= x <= 2
    # t=(x-1)/x. The remainder after 128 terms is at most 2^(-128)/129.
    t = 1 - 1 / Q(x)
    a, b = t.numerator, t.denominator
    num, den, lower = UNIT, 1, 0
    for r in range(1, 129):
        num *= a
        den *= b
        lower += num // (den * r)
    return Box(Q(lower, UNIT), Q(lower + 129, UNIT))


LOG2 = small_log(2)


@lru_cache(None)
def log(x):
    assert x > 0 and isinstance(x, (int, Q))
    x = Q(x)
    k = x.numerator.bit_length() - x.denominator.bit_length()
    residue = x * Q(2)**(-k)
    if residue < 1:
        k -= 1
        residue *= 2
    return k * LOG2 + small_log(residue)


def entropy(x, y):
    assert 0 < y < x
    return x * log(x) - y * log(y) - (x-y) * log(x-y)


def mobius(q, v):
    return (v/2) * log(q) - entropy(2-v, v)


def sawin(q, u, v):
    assert u <= v and u + v < 1
    return mobius(q, v) - entropy(1-v, u)


def elementary():
    x, xhi, y, yhi = map(Q, (".37498", ".37499", ".331", ".332"))
    cut, delta = Q(11, 32) - Q(1, 5000), Q(1, 10000)
    d = min((1+y)/4, 1-2*cut) - delta
    assert d > Q(1, 4) and 4*d < 1+y and d + 2*cut < 1
    assert 1-2*d == Q(".3744") < x
    assert 3*yhi < 1 and (1+yhi)/4 + 2*yhi < 1
    assert Q(".2") + 2*xhi < 1
    assert 4*Q(".250005") < 1+Q(1, 3) and Q(".250005") + 2*xhi < 1
    assert Q(".47") < Q(".48") < HALF
    assert 2*cut+x > 1 and 2*y+Q(".47") > 1 and 3*x > 1
    # q=625: long low-low and high-high parts both use section 4 of 34.
    rp = Q(6, 17)
    assert xhi < rp + (1-2*rp)/5
    assert 4*(Q(".415")-x) < 1-2*Q(".415")
    assert sawin(1070, Q(11, 32), Q(3, 8)).hi < 0
    assert sawin(1071, Q(11, 32), Q(3, 8)).lo > 0
    endpoint = Q(".413")
    boxes = [sawin(1087, cut, x), sawin(1087, y, Q(".47")),
             mobius(151, Q(997, 3000)), mobius(625, endpoint) - (1-endpoint)*LOG2]
    floors = [r.nanofloor() for r in boxes]
    assert min(floors) > 0
    print("Z1, Z2 margins x 10^9 rounded down:", floors)


def geometry(label, q, p, b, f, U, V, W, u, v):
    b, f, U, V, W, u, v = map(Q, (b, f, U, V, W, u, v))
    assert u+v == 1-b and Q(".331") <= u <= v and 2*u+v > 1
    if u < v:
        assert Q(".19") < u <= v < Q(".42")
        slack = 1-2*v-(p-1)*(v-u)
        assert slack == Q(".00696") > 0
    assert HALF < f < 1-Q(1, p)
    assert 0 < U < 1 and 0 < V <= 1 and 0 < W <= 1
    assert U*(1+2*V) < 1 and U*W < 1
    s = HALF * log(q)
    z = f*b/(2*(1+b-f*b))
    H, R = 33, Q(9, 7)
    assert q*z*z > 1 and R*R < H and H*R*R < q
    # Each row is (cost per N_0, saving per ell).
    g = log(1+2*z)
    i = log(1+Q(1, H))
    rows = [(g, f*(s+log(z))-g),
            (i + HALF*log(1+1/(H*R)), i + HALF*(s-HALF*log(H)-log(R)))]
    # Evaluate the substituted rational functions as polynomials in U,V,W.
    P = (2*U+V+3*U*V)/(1-U-2*U*V)
    T = (U+W+2*U*W)/(1-U*W)
    assert U < P < 1 and P > V and T > W
    k1, k2 = P/V, T/W
    factor = (U/P)**2 / k2**4
    cost = log(k1) + HALF*log(1+factor)
    for a, c in ((HALF, HALF), (f, HALF), (f, f)):
        # D0, e0, c1, c2 coefficients of ell at t=0, r=N0+ell.
        beta = a*s + (a+c-1)*log(U) - (2*c-1)*log(P)
        beta = beta - (1-2*c)*log(k1) - (3*c)*log(k2)
        rows.append((cost, beta))
    margins = []
    for C, B in rows:
        assert C.lo > 0 and B.lo > 0 and (s-B-log(3)).lo > 0
        margins.append((b*B-C).nanofloor())
    margins.append(sawin(q, u, v).nanofloor())
    assert min(margins) > 0
    print(label, q, *margins)
    return f


def euler_check():
    """Check the two residue substitutions against direct binomial extraction."""
    @lru_cache(None)
    def direct(a, m, i, j):
        if m == 0:
            return int(i == j == 0)
        k = i + j
        if k < m:
            return 0
        return (-1)**(k-m) * comb(k-1, m-1) * comb(k, i) * a**i

    @lru_cache(None)
    def new(a, m, i, j):
        if i < 0 or j < 0:
            return 0
        if m == 0:
            return int(i == j == 0)
        return (a*new(a, m-1, i-1, j) + new(a, m-1, i, j-1)
                + (a+1)*new(a, m-1, i-1, j-1) + (a-1)*new(a, m, i-1, j)
                + a*new(a, m, i-1, j-1))

    def compare(D, e, c1, c2, separate):
        c = c1+c2
        left = right = 0
        for i in range(D+1):
            for j in range((c1 if separate else c)+1):
                for k in range(D-i+1):
                    for h in range((c2 if separate else c-j)+1):
                        factor = (comb(c1, j)*comb(c2, h) if separate else comb(c, j+h))
                        left += (comb(D, i+k)*factor*direct(2, c1+e, i, j)
                                 * direct(1, c2, k, h))
                        right += ((-1)**(D+c-i-j-k-h)*new(2, c1+e, i, j)
                                  * new(1, c2, k, h))
        assert (-1)**(D-e)*left == right, (D, e, c1, c2, separate)

    count = 0
    for D in range(1, 7):
        for e in range(1, D+1):
            for c1 in range(4):
                for c2 in range(4):
                    for separate in (False, True):
                        compare(D, e, c1, c2, separate)
                        count += 1
    print("Binomial vs transformed Euler coefficients:", count)


def check_sieve_interface():
    """Section 4. Finite identities, including repeated factors in Y_0."""
    gaps = [sawin(1087,Q(11,32),Q(3,8)), sawin(625,Q(6,17),Q(7,17))]
    assert [x.nanofloor() for x in gaps] == [2927176,20613837]
    print("Updated corner margins x 10^9 rounded down:", [x.nanofloor() for x in gaps])

    @lru_cache(None)
    def gamma(deg, powers):
        # Sum over the exponents of the complementary squarefree factor.
        result = [0]*(1+sum(d*e for d,e in zip(deg,powers)))
        for b in product(*(range(1+min(e,1)) for e in powers)):
            j = sum(d*(e-a) for d,e,a in zip(deg,powers,b))
            result[j] += (-1)**sum(b)
        return tuple(result)

    checked = 0
    for d,e in product(range(1,6), repeat=2):
        deg = (d,e,3)
        for a,b in product(range(5),repeat=2):
            powers = (a,b,1)
            for P in product((0,1),(0,1),(0,)):
                lhs = gamma(deg,tuple(s+t for s,t in zip(P,powers)))
                rhs = [0]*len(lhs)
                for B in product(*(range(1+s) for s in P)):
                    shift = sum((s-t)*u for s,t,u in zip(P,B,deg))
                    for D in product(*(range(1+s*t) for s,t in zip(P,powers))):
                        row = gamma(deg,tuple(s-t for s,t in zip(powers,D)))
                        for j,c in enumerate(row):
                            rhs[j+shift] += c*(-1)**sum(B)
                assert lhs==tuple(rhs)
                checked += 1
    print("Shifted two-block identity (107.6):",checked)

    # Integrate the D-divisibility indicators first or last. Both are exact.
    sizes = (3,3,3,9,9,9)
    hits = tuple(product((0,1),repeat=len(sizes)))
    def mean_R(prob):
        ans = Q(0)
        for h in hits:
            b,c = sum(h[:3]),sum(h[3:])
            upper_b,upper_c = 1-b+comb(b,2),1-c+comb(c,2)
            r = comb(b,3)*upper_c+comb(c,3)*upper_b
            assert 0 <= upper_b*upper_c-int(b+c==0) <= r
            weight = Q(r)
            for t,p in zip(h,prob):
                weight *= p if t else (1-p)
            ans += weight
        return ans
    forced_probs = [1-(1-Q(1,size))**3 for size in sizes]
    for nu in ((1,)*6,(2,)*6,(1,2,2,1,1,2)):
        base = [Q(k,size) for k,size in zip(nu,sizes)]
        tilted = [1-(1-p)*(1-r) for p,r in zip(base,forced_probs)]
        integrated = Q(0)
        for mask in hits:
            weight = Q(1)
            for t,r in zip(mask,forced_probs):
                weight *= r if t else (1-r)
            integrated += weight*mean_R([1 if t else p for t,p in zip(mask,base)])
        assert integrated == mean_R(tilted)
    print("Exact tilted Bonferroni checks:",3*len(hits)**2)


def audit():
    check_sieve_interface()
    elementary()
    euler_check()
    print("Test q G I N0 N1 N2 Sawin (x 10^9, rounded down)")
    single = geometry("S1", 827, 29, ".2298", ".924", ".0036", ".054", ".054",
                      ".3851", ".3851")
    d1 = geometry("D1", 773, 773, ".2234", ".9745", ".00605", ".075", ".988",
                  ".38816", ".38844")
    # Independent diagonal replacement. No use of section 4 of 34 at 773.
    direct = geometry("D0", 773, 773, ".22326", ".9747", ".00605", ".075", ".988",
                      ".38837", ".38837")
    d2 = geometry("D2", 787, 787, ".2242", ".9745", ".00605", ".075", ".988",
                  ".3879", ".3879")
    d3 = geometry("D3", 841, 29, ".2300", ".960", ".0060", ".075", ".988",
                  ".3850", ".3850")
    # Trial division by the least possible prime factor, then remove its powers.
    fields = {}
    for q in range(5, 1277, 2):
        p = next((i for i in range(3, isqrt(q)+1, 2) if q % i == 0), q)
        if p < 5:
            continue
        t = q
        while t % p == 0:
            t //= p
        if t == 1:
            fields[q] = p
    assert len(fields) == 215
    for q, p in fields.items():
        if 827 <= q < 1087:
            assert p >= 29 and single < 1-Q(1, p)
        if 773 <= q < 841:
            assert p == q and (q == 773 or q >= 787)
            assert (d1 if q == 773 else d2) < 1-Q(1, p)
            assert direct < 1-Q(1, p)
        if 841 <= q < 1087:
            assert p >= 29 and d3 < 1-Q(1, p)
    for cutoff, old, target in ((1087, 1091, 189), (827, 841, 150), (773, 841, 143)):
        add = [q for q in fields if cutoff <= q < old]
        remain = [q for q in fields if q < cutoff and q != 625]
        ext = [q for q in remain if q != fields[q]]
        assert len(remain) == target
        print("cutoff", cutoff, "vs", old, "adds", add, "remaining", len(remain),
              "prime", len(remain)-len(ext), "extensions", ext)


if __name__ == "__main__":
    audit()
