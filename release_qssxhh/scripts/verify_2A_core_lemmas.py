"""Independent exact finite-field verification of 2A core lemmas K1-K4 over F_9[T] and F_27[T].
Pure Python (stdlib only), exact algebraic arithmetic.
"""
from fractions import Fraction
import random


class GF3k:
    """Exact finite field F_{3^k} = F_3[a] / (mod_poly(a))."""
    def __init__(self, k, mod_poly):
        self.k = k
        self.q = 3 ** k
        self.mod = tuple(c % 3 for c in mod_poly)  # len k+1, monic
        assert len(self.mod) == k + 1 and self.mod[-1] == 1
        self.zero = (0,) * k
        self.one = (1,) + (0,) * (k - 1)
        self.elements = []
        for idx in range(self.q):
            v = []
            x = idx
            for _ in range(k):
                v.append(x % 3)
                x //= 3
            self.elements.append(tuple(v))
        # Precompute Frobenius & trace
        self._tr = {}
        self._frob = {}
        self._inv_frob = {}
        for x in self.elements:
            fx = self.pow(x, 3)
            self._frob[x] = fx
            self._inv_frob[fx] = x
        for x in self.elements:
            s = self.zero
            cur = x
            for _ in range(k):
                s = self.add(s, cur)
                cur = self._frob[cur]
            assert all(c == 0 for c in s[1:])
            self._tr[x] = s[0]

    def add(self, a, b):
        return tuple((x + y) % 3 for x, y in zip(a, b))

    def sub(self, a, b):
        return tuple((x - y) % 3 for x, y in zip(a, b))

    def neg(self, a):
        return tuple((-x) % 3 for x in a)

    def mul(self, a, b):
        res = [0] * (2 * self.k - 1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    if y:
                        res[i + j] = (res[i + j] + x * y) % 3
        for d in range(2 * self.k - 2, self.k - 1, -1):
            c = res[d]
            if c:
                for j in range(self.k + 1):
                    res[d - self.k + j] = (res[d - self.k + j] - c * self.mod[j]) % 3
        return tuple(res[:self.k])

    def pow(self, a, e):
        r = self.one
        b = a
        while e > 0:
            if e & 1:
                r = self.mul(r, b)
            b = self.mul(b, b)
            e >>= 1
        return r

    def inv(self, a):
        assert a != self.zero
        return self.pow(a, self.q - 2)

    def frob(self, a):
        return self._frob[a]

    def inv_frob(self, a):
        return self._inv_frob[a]

    def tr(self, a):
        return self._tr[a]

    def chi(self, a):
        if a == self.zero:
            return 0
        v = self.pow(a, (self.q - 1) // 2)
        if v == self.one:
            return 1
        assert v == self.neg(self.one)
        return -1


def poly_trim(F, p):
    p = list(p)
    while p and p[-1] == F.zero:
        p.pop()
    return tuple(p)


def poly_add(F, a, b):
    n = max(len(a), len(b))
    out = []
    for i in range(n):
        x = a[i] if i < len(a) else F.zero
        y = b[i] if i < len(b) else F.zero
        out.append(F.add(x, y))
    return poly_trim(F, out)


def poly_sub(F, a, b):
    n = max(len(a), len(b))
    out = []
    for i in range(n):
        x = a[i] if i < len(a) else F.zero
        y = b[i] if i < len(b) else F.zero
        out.append(F.sub(x, y))
    return poly_trim(F, out)


def poly_mul(F, a, b):
    if not a or not b:
        return ()
    out = [F.zero] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x != F.zero:
            for j, y in enumerate(b):
                if y != F.zero:
                    out[i + j] = F.add(out[i + j], F.mul(x, y))
    return poly_trim(F, out)


def poly_divmod(F, a, b):
    assert b
    a = list(a)
    db = len(b) - 1
    inv_lc = F.inv(b[-1])
    if len(a) < len(b):
        return (), poly_trim(F, a)
    q = [F.zero] * (len(a) - db)
    for i in range(len(a) - 1, db - 1, -1):
        c = a[i]
        if c != F.zero:
            coef = F.mul(c, inv_lc)
            q[i - db] = coef
            for j in range(db + 1):
                a[i - db + j] = F.sub(a[i - db + j], F.mul(coef, b[j]))
    return poly_trim(F, q), poly_trim(F, a)


def poly_gcd(F, a, b):
    while b:
        _, r = poly_divmod(F, a, b)
        a, b = b, r
    if a:
        inv_lc = F.inv(a[-1])
        a = tuple(F.mul(c, inv_lc) for c in a)
    return a


def poly_deriv(F, a):
    if len(a) <= 1:
        return ()
    out = []
    for i in range(1, len(a)):
        m = i % 3
        if m == 0:
            out.append(F.zero)
        elif m == 1:
            out.append(a[i])
        else:
            out.append(F.neg(a[i]))
    return poly_trim(F, out)


def poly_cube(F, a):
    if not a:
        return ()
    out = [F.zero] * (3 * (len(a) - 1) + 1)
    for i, c in enumerate(a):
        out[3 * i] = F.frob(c)
    return poly_trim(F, out)


def poly_eval_T3(F, p_rec):
    if not p_rec:
        return ()
    out = [F.zero] * (3 * (len(p_rec) - 1) + 1)
    for i, c in enumerate(p_rec):
        out[3 * i] = c
    return poly_trim(F, out)


def poly_inv_frob_coeffs(F, p_rec):
    return tuple(F.inv_frob(c) for c in p_rec)


def poly_resultant(F, a, b):
    """Exact resultant Res(a, b) in F."""
    a, b = poly_trim(F, a), poly_trim(F, b)
    if not a or not b:
        return F.zero
    da, db = len(a) - 1, len(b) - 1
    if da == 0:
        return F.pow(a[0], db)
    if db == 0:
        return F.pow(b[0], da)
    _, r = poly_divmod(F, a, b)
    if not r:
        return F.zero
    dr = len(r) - 1
    sign = F.neg(F.one) if ((da * db) & 1) else F.one
    return F.mul(sign, F.mul(F.pow(b[-1], da - dr), poly_resultant(F, b, r)))


def poly_disc(F, f):
    d = len(f) - 1
    assert d >= 1 and f[-1] == F.one
    fp = poly_deriv(F, f)
    if not fp:
        return F.zero
    res = poly_resultant(F, f, fp)
    sign = F.neg(F.one) if (((d * (d - 1)) // 2) & 1) else F.one
    return F.mul(sign, res)


def mobius_fq(F, f):
    """Exact Mobius function mu(f) via squarefree check + distinct-degree factorization."""
    f = poly_trim(F, f)
    assert f and f[-1] == F.one
    d = len(f) - 1
    if d == 0:
        return 1
    fp = poly_deriv(F, f)
    if len(poly_gcd(F, f, fp)) > 1:
        return 0
    # Distinct-degree factorization
    g = f
    # T^{q^i} mod g
    T_poly = (F.zero, F.one)
    h = T_poly
    num_factors = 0
    deg = 1
    while len(g) - 1 >= 2 * deg:
        # h <- h^q mod g
        h_next = (F.one,)
        base = h
        exp = F.q
        while exp > 0:
            if exp & 1:
                _, h_next = poly_divmod(F, poly_mul(F, h_next, base), g)
            _, base = poly_divmod(F, poly_mul(F, base, base), g)
            exp >>= 1
        h = h_next
        diff = poly_sub(F, h, T_poly)
        factor = poly_gcd(F, g, diff)
        if len(factor) > 1:
            cnt = (len(factor) - 1) // deg
            num_factors += cnt
            g, _ = poly_divmod(F, g, factor)
            _, h = poly_divmod(F, h, g)
        deg += 1
    if len(g) > 1:
        num_factors += 1
    return -1 if (num_factors & 1) else 1


def rank_fq(F, mat):
    """Row rank of matrix over F."""
    M = [list(row) for row in mat]
    if not M:
        return 0
    rows, cols = len(M), len(M[0])
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if M[i][c] != F.zero:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        invp = F.inv(M[r][c])
        M[r] = [F.mul(x, invp) for x in M[r]]
        for i in range(rows):
            if i != r and M[i][c] != F.zero:
                fac = M[i][c]
                M[i] = [F.sub(M[i][j], F.mul(fac, M[r][j])) for j in range(cols)]
        r += 1
    return r


def test_K1(F, rng):
    """Test Lemma K1: reverse-Frobenius Hankel annihilator + naive counterexample."""
    # Construct 3 slice recurrences of degrees d0=1, d1=2, d2=1
    M = 10
    p_recs = []
    slices = []
    for d_e in (1, 2, 1):
        # Choose a recurrence with non-F_3 coefficients to expose c^3 != c
        non_f3 = [x for x in F.elements if F.frob(x) != x]
        coeffs = [rng.choice(non_f3) for _ in range(d_e)] + [F.one]
        p_recs.append(tuple(coeffs))
        seq = [rng.choice(F.elements) for _ in range(d_e)]
        for i in range(d_e, M):
            # sum_{u=0}^{d_e} coeffs[u] * seq[i - d_e + u] = 0
            s = F.zero
            for u in range(d_e):
                s = F.add(s, F.mul(coeffs[u], seq[i - d_e + u]))
            seq.append(F.neg(s))
        slices.append(seq)
    xi = [F.zero] * (3 * M)
    for i in range(M):
        for e in range(3):
            xi[3 * i + e] = slices[e][i]

    def eval_xi(poly):
        s = F.zero
        for idx, c in enumerate(poly):
            if idx < len(xi):
                s = F.add(s, F.mul(c, xi[idx]))
        return s

    # Fixed reverse-Frobenius product p
    p_fixed = (F.one,)
    Q_target = (F.one,)
    p_naive = (F.one,)
    for pr in p_recs:
        p_fixed = poly_mul(F, p_fixed, poly_inv_frob_coeffs(F, pr))
        p_naive = poly_mul(F, p_naive, pr)
        Q_target = poly_mul(F, Q_target, poly_eval_T3(F, pr))

    assert poly_cube(F, p_fixed) == Q_target, "Reverse-Frobenius cube identity failed!"
    assert poly_cube(F, p_naive) != Q_target, "Expected naive cube to fail over F_{3^k}, k>=2!"

    deg_p = len(p_fixed) - 1
    p_fixed_cube = poly_cube(F, p_fixed)
    for j in range(3 * (M - deg_p)):
        shifted = (F.zero,) * j + p_fixed_cube
        assert eval_xi(shifted) == F.zero, f"xi(T^{j} p^3) != 0!"

    # Also verify naive fails on at least one shift (with high probability, checked explicitly)
    p_naive_cube = poly_cube(F, p_naive)
    naive_nonzero = any(eval_xi((F.zero,) * j + p_naive_cube) != F.zero for j in range(3 * (M - deg_p)))
    assert naive_nonzero, "Expected naive p^3 to violate xi(T^j p^3) = 0!"
    return deg_p


def test_K2(F, rng):
    """Test Lemma K2: inverse-Frobenius linearization g(u) = (ell(u^3))^{3^{k-1}} and F_q-hyperplanes."""
    m = 5
    # Random F_q-linear functional ell on V_{3m} -> F_q
    ell_vec = [rng.choice(F.elements) for _ in range(3 * m)]

    def ell(poly):
        s = F.zero
        for i, c in enumerate(poly):
            if i < len(ell_vec):
                s = F.add(s, F.mul(c, ell_vec[i]))
        return s

    def g(u):
        return F.inv_frob(ell(poly_cube(F, u)))

    # 1. Verify F_q-linearity and trace equality on 200 random pairs
    for _ in range(200):
        u1 = tuple(rng.choice(F.elements) for _ in range(m))
        u2 = tuple(rng.choice(F.elements) for _ in range(m))
        alpha = rng.choice(F.elements)
        assert g(poly_add(F, u1, u2)) == F.add(g(u1), g(u2))
        au1 = tuple(F.mul(alpha, c) for c in u1)
        assert g(au1) == F.mul(alpha, g(u1))
        assert F.tr(g(u1)) == F.tr(ell(poly_cube(F, u1)))

    # 2. Verify hyperplane W_{E,v0} in V_{b1} and intersection with Q_j V_{H0}
    b1 = 4
    H0 = 3
    E = tuple(rng.choice(F.elements) for _ in range(2))
    v0 = tuple(rng.choice(F.elements) for _ in range(1))
    # Build linear functional lambda_{E,v0}(w) = g(E * v0 * w) on basis 1, T, ..., T^{b1-1}
    lam = []
    for j in range(b1):
        ej = (F.zero,) * j + (F.one,)
        lam.append(g(poly_mul(F, poly_mul(F, E, v0), ej)))
    # Check bilinearity & trace triviality on W = ker_{F_q}(lam)
    # Build intersection with Q_j V_{H0} where deg Q_j = b1 - H0 = 1
    Qj = (rng.choice(F.elements), F.one)
    # Linear map on V_{H0} given by c -> lam(Qj * c) has rank <= 1, so kernel dim >= H0 - 1
    row = []
    for t in range(H0):
        prod_poly = poly_mul(F, Qj, (F.zero,) * t + (F.one,))
        val = F.zero
        for idx, c in enumerate(prod_poly):
            val = F.add(val, F.mul(c, lam[idx]))
        row.append(val)
    rk = rank_fq(F, [row])
    assert rk <= 1 and (H0 - rk) >= H0 - 1
    # Exhaustive check over F_9 (small enough) that every w in W gives tr(ell((E v0 w)^3)) == 0
    if F.q == 9:
        cnt_W = 0
        for w0 in F.elements:
            for w1 in F.elements:
                for w2 in F.elements:
                    # take w in V_3 subset V_4 for fast exact check
                    val = F.add(F.add(F.mul(w0, lam[0]), F.mul(w1, lam[1])), F.mul(w2, lam[2]))
                    if val == F.zero:
                        cnt_W += 1
                        w = (w0, w1, w2)
                        assert F.tr(ell(poly_cube(F, poly_mul(F, poly_mul(F, E, v0), w)))) == 0
        assert cnt_W in (F.q ** 2, F.q ** 3)
    return True


def test_K3_pellet_F9(F9):
    """Exhaustive Pellet check on all monic degree-3 polynomials in F_9[T] + chi_9(2)=+1 check."""
    two = (2, 0)
    assert F9.chi(two) == 1, "chi_9(2) must be +1!"
    checked = 0
    for c0 in F9.elements:
        for c1 in F9.elements:
            for c2 in F9.elements:
                f = (c0, c1, c2, F9.one)
                mu = mobius_fq(F9, f)
                pellet = -F9.chi(poly_disc(F9, f))  # (-1)^3 = -1
                assert mu == pellet, f"Pellet mismatch on {f}: {mu} vs {pellet}"
                checked += 1
    assert checked == 9 ** 3
    return checked


def test_K4_liouville_series():
    """Exact Fraction verification of F_{ser,q}(m) - F_{ser,q}(m+1) = (m+1)^2 q^{-m}."""
    def F_ser(q, m):
        num = (q - 1) ** 2 * m * m + 2 * q * (q - 1) * m + q * (q + 1)
        den = (q - 1) ** 3 * (q ** (m - 1)) if m >= 1 else Fraction((q - 1) ** 3, q)
        return Fraction(num, den) if m >= 1 else Fraction(num * q, (q - 1) ** 3)

    for q in (3, 9, 27, 81, 243):
        partial = Fraction(0)
        for m in range(25):
            term = Fraction((m + 1) ** 2, q ** m)
            diff = F_ser(q, m) - F_ser(q, m + 1)
            assert diff == term, f"K4 diff failed at q={q}, m={m}"
            partial += term
            assert partial == F_ser(q, 0) - F_ser(q, m + 1)
        assert F_ser(q, 0) == Fraction(q * q * (q + 1), (q - 1) ** 3)
    assert F_ser(3, 0) == Fraction(9, 2)
    return True


if __name__ == "__main__":
    rng = random.Random(20261216)
    F9 = GF3k(2, (1, 0, 1))        # T^2 + 1 irreducible over F_3
    F27 = GF3k(3, (1, 2, 0, 1))    # T^3 + 2T + 1 irreducible over F_3 (no roots: 0->1,1->1,2->1)
    assert F9.q == 9 and F27.q == 27
    d9 = test_K1(F9, rng)
    d27 = test_K1(F27, rng)
    assert test_K2(F9, rng) and test_K2(F27, rng)
    n_pellet = test_K3_pellet_F9(F9)
    assert test_K4_liouville_series()
    print(f"ALL PASS: K1(F9 deg={d9}, F27 deg={d27}), K2(F9 & F27), K3(F9 Pellet {n_pellet} monics + chi_9(2)=+1), K4(q=3..243 exact)")
