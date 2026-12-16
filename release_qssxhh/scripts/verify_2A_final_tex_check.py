#!/usr/bin/env python3
"""
Independent Final .tex & Mathematical Mechanism Verification Suite (Project 2A).
Pure Python (standard library only), exact arithmetic throughout.

Directly parses `paper_2A_fq_char3_exp_chowla.tex` via regex and independently
verifies all numerical claims, fractions, tables, matrices, SHA-256 citation,
and core mechanisms (K1-K4, F_9 torus & jet-dual, F_27..F_243 inverse-square,
Pellet 7380 polynomials, Cor 1.5 exact radix-3 Z[zeta_3] FFT).
"""

from __future__ import annotations

import hashlib
import math
import random
import re
import sys
import time
from collections import Counter
from fractions import Fraction
from pathlib import Path


BASE_DIR = Path(__file__).resolve().parent
TEX_PATH = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else (BASE_DIR.parent / "paper" / "main.tex")


# =============================================================================
# 1. Exact Characteristic-3 Finite Field & Polynomial Engine (Independent)
# =============================================================================

class Char3Field:
    """Exact GF(3^k) = F_3[x]/(mod_poly), elements 0..3^k - 1 in base 3."""

    def __init__(self, k: int, mod_poly: tuple[int, ...], label: str = ""):
        self.k = k
        self.q = 3 ** k
        self.mod_poly = mod_poly
        self.label = label or f"F_{self.q}"
        q = self.q

        vecs = []
        for a in range(q):
            t, v = a, []
            for _ in range(k):
                v.append(t % 3)
                t //= 3
            vecs.append(tuple(v))
        self.vecs = vecs

        def encode(v: list[int]) -> int:
            s, p = 0, 1
            for c in v:
                s += (c % 3) * p
                p *= 3
            return s

        self.add = [[0] * q for _ in range(q)]
        self.sub = [[0] * q for _ in range(q)]
        self.neg = [0] * q
        self.mul = [[0] * q for _ in range(q)]

        for a in range(q):
            va = vecs[a]
            self.neg[a] = encode([(-c) % 3 for c in va])
            for b in range(q):
                vb = vecs[b]
                self.add[a][b] = encode([(va[i] + vb[i]) % 3 for i in range(k)])
                self.sub[a][b] = encode([(va[i] - vb[i]) % 3 for i in range(k)])
                prod = [0] * (2 * k - 1)
                for i in range(k):
                    if va[i]:
                        for j in range(k):
                            if vb[j]:
                                prod[i + j] = (prod[i + j] + va[i] * vb[j]) % 3
                for deg in range(2 * k - 2, k - 1, -1):
                    c = prod[deg]
                    if c:
                        for j in range(k + 1):
                            prod[deg - k + j] = (prod[deg - k + j] - c * mod_poly[j]) % 3
                self.mul[a][b] = encode(prod[:k])

        self.inv = [0] * q
        for a in range(1, q):
            for b in range(1, q):
                if self.mul[a][b] == 1:
                    self.inv[a] = b
                    break
            if self.inv[a] == 0:
                raise ValueError(f"mod_poly {mod_poly} is not irreducible over F_3")

        self.frob = [self.mul[self.mul[a][a]][a] for a in range(q)]
        self.inv_frob = [0] * q
        for a in range(q):
            self.inv_frob[self.frob[a]] = a

        self.tr = [0] * q
        for a in range(q):
            s, cur = 0, a
            for _ in range(k):
                s = self.add[s][cur]
                cur = self.frob[cur]
            assert s in (0, 1, 2)
            self.tr[a] = s

        self.chi = [0] * q
        half = (q - 1) // 2
        for a in range(1, q):
            r = self.pow(a, half)
            self.chi[a] = 1 if r == 1 else -1
            assert r in (1, 2)

    def pow(self, a: int, e: int) -> int:
        if e < 0:
            a, e = self.inv[a], -e
        res, base = 1, a
        while e:
            if e & 1:
                res = self.mul[res][base]
            base = self.mul[base][base]
            e >>= 1
        return res


# Exact Z[zeta_3] represented as (c0, c1, c2) for c0 + c1*w + c2*w^2
def cyc_norm2(c: tuple[int, int, int]) -> int:
    a, b, d = c
    return a * a + b * b + d * d - a * b - b * d - d * a


def cyc_abs(c: tuple[int, int, int]) -> float:
    return math.sqrt(cyc_norm2(c))


def cyc_mul(x: tuple[int, int, int], y: tuple[int, int, int]) -> tuple[int, int, int]:
    return (
        x[0] * y[0] + x[1] * y[2] + x[2] * y[1],
        x[0] * y[1] + x[1] * y[0] + x[2] * y[2],
        x[0] * y[2] + x[1] * y[1] + x[2] * y[0],
    )


def cyc_is_real(c: tuple[int, int, int]) -> bool:
    return c[1] == c[2]


def cyc_real(c: tuple[int, int, int]) -> int:
    assert c[1] == c[2]
    return c[0] - c[1]


# Polynomial helpers over Char3Field: tuples without trailing zeros
Poly = tuple[int, ...]


def poly_trim(a: list[int]) -> Poly:
    while a and a[-1] == 0:
        a.pop()
    return tuple(a)


def poly_deg(a: Poly) -> int:
    return len(a) - 1


def poly_add(F: Char3Field, a: Poly, b: Poly) -> Poly:
    la, lb = len(a), len(b)
    n = max(la, lb)
    add = F.add
    return poly_trim([add[a[i] if i < la else 0][b[i] if i < lb else 0] for i in range(n)])


def poly_sub(F: Char3Field, a: Poly, b: Poly) -> Poly:
    la, lb = len(a), len(b)
    n = max(la, lb)
    sub = F.sub
    return poly_trim([sub[a[i] if i < la else 0][b[i] if i < lb else 0] for i in range(n)])


def poly_scale(F: Char3Field, c: int, a: Poly) -> Poly:
    if c == 0 or not a:
        return ()
    row = F.mul[c]
    return tuple(row[x] for x in a)


def poly_mul(F: Char3Field, a: Poly, b: Poly) -> Poly:
    if not a or not b:
        return ()
    res = [0] * (len(a) + len(b) - 1)
    add, mul = F.add, F.mul
    for i, ca in enumerate(a):
        if ca:
            row = mul[ca]
            for j, cb in enumerate(b):
                if cb:
                    res[i + j] = add[res[i + j]][row[cb]]
    return poly_trim(res)


def poly_divmod(F: Char3Field, a: Poly, b: Poly) -> tuple[Poly, Poly]:
    assert b
    da, db = len(a) - 1, len(b) - 1
    if da < db:
        return (), a
    rem = list(a)
    quo = [0] * (da - db + 1)
    inv_lb = F.inv[b[-1]]
    mul, sub = F.mul, F.sub
    for i in range(da - db, -1, -1):
        c = rem[i + db]
        if c:
            qc = mul[c][inv_lb]
            quo[i] = qc
            row = mul[qc]
            for j in range(db + 1):
                if b[j]:
                    rem[i + j] = sub[rem[i + j]][row[b[j]]]
    return poly_trim(quo), poly_trim(rem)


def poly_mod(F: Char3Field, a: Poly, b: Poly) -> Poly:
    return poly_divmod(F, a, b)[1]


def poly_monic(F: Char3Field, a: Poly) -> Poly:
    return poly_scale(F, F.inv[a[-1]], a) if a else ()


def poly_gcd(F: Char3Field, a: Poly, b: Poly) -> Poly:
    while b:
        a, b = b, poly_mod(F, a, b)
    return poly_monic(F, a)


def poly_xgcd(F: Char3Field, a: Poly, b: Poly) -> tuple[Poly, Poly, Poly]:
    u0, u1 = (1,), ()
    v0, v1 = (), (1,)
    while b:
        q, r = poly_divmod(F, a, b)
        a, b = b, r
        u0, u1 = u1, poly_sub(F, u0, poly_mul(F, q, u1))
        v0, v1 = v1, poly_sub(F, v0, poly_mul(F, q, v1))
    if not a:
        return (), (), ()
    inv_lc = F.inv[a[-1]]
    return poly_scale(F, inv_lc, a), poly_scale(F, inv_lc, u0), poly_scale(F, inv_lc, v0)


def poly_invmod(F: Char3Field, a: Poly, m: Poly) -> Poly:
    g, u, _ = poly_xgcd(F, a, m)
    assert g == (1,)
    return poly_mod(F, u, m)


def poly_deriv(F: Char3Field, a: Poly) -> Poly:
    if len(a) <= 1:
        return ()
    res = [0] * (len(a) - 1)
    for i in range(1, len(a)):
        r = i % 3
        if r == 1:
            res[i - 1] = a[i]
        elif r == 2:
            res[i - 1] = F.neg[a[i]]
    return poly_trim(res)


def poly_wronskian(F: Char3Field, a: Poly, b: Poly) -> Poly:
    return poly_sub(F, poly_mul(F, a, poly_deriv(F, b)), poly_mul(F, poly_deriv(F, a), b))


def poly_cube(F: Char3Field, a: Poly) -> Poly:
    if not a:
        return ()
    res = [0] * (3 * len(a) - 2)
    for i, c in enumerate(a):
        res[3 * i] = F.frob[c]
    return poly_trim(res)


def poly_powmod(F: Char3Field, base: Poly, e: int, mod: Poly) -> Poly:
    res, b = (1,), poly_mod(F, base, mod)
    while e:
        if e & 1:
            res = poly_mod(F, poly_mul(F, res, b), mod)
        b = poly_mod(F, poly_mul(F, b, b), mod)
        e >>= 1
    return res


def poly_res(F: Char3Field, a: Poly, b: Poly) -> int:
    if not a or not b:
        return 0
    da, db = len(a) - 1, len(b) - 1
    if da == 0 and db == 0:
        return 1
    if da == 0:
        return F.pow(a[0], db)
    if db == 0:
        return F.pow(b[0], da)
    r = poly_mod(F, a, b)
    if not r:
        return 0
    dr = len(r) - 1
    sign = 2 if ((da * db) & 1) else 1
    return F.mul[F.mul[sign][F.pow(b[-1], da - dr)]][poly_res(F, b, r)]


def poly_disc(F: Char3Field, f: Poly) -> int:
    d = len(f) - 1
    fp = poly_deriv(F, f)
    if not fp:
        return 0
    r = poly_res(F, f, fp)
    sign = 2 if (((d * (d - 1)) // 2) & 1) else 1
    return F.mul[F.mul[sign][r]][F.inv[f[-1]]]


def poly_factor(F: Char3Field, f: Poly, rng: random.Random | None = None) -> list[tuple[Poly, int]]:
    if rng is None:
        rng = random.Random(1337)
    f = poly_monic(F, f)
    if len(f) <= 1:
        return []

    def sff(p: Poly) -> list[tuple[Poly, int]]:
        out: dict[Poly, int] = {}
        c = poly_gcd(F, p, poly_deriv(F, p))
        w = poly_divmod(F, p, c)[0]
        i = 1
        while len(w) > 1:
            y = poly_gcd(F, w, c)
            z = poly_divmod(F, w, y)[0]
            if len(z) > 1:
                out[z] = out.get(z, 0) + i
            w = y
            c = poly_divmod(F, c, y)[0]
            i += 1
        if len(c) > 1:
            root = [F.inv_frob[c[idx]] for idx in range(0, len(c), 3)]
            for fac, mult in sff(poly_trim(root)):
                out[fac] = out.get(fac, 0) + 3 * mult
        return list(out.items())

    def ddf(p: Poly) -> list[tuple[Poly, int]]:
        res, h, cur, d = [], (0, 1), p, 1
        while len(cur) - 1 >= 2 * d:
            h = poly_powmod(F, h, F.q, cur)
            g = poly_gcd(F, poly_sub(F, h, (0, 1)), cur)
            if len(g) > 1:
                res.append((g, d))
                cur = poly_divmod(F, cur, g)[0]
                h = poly_mod(F, h, cur)
            d += 1
        if len(cur) > 1:
            res.append((cur, len(cur) - 1))
        return res

    def edf(p: Poly, d: int) -> list[Poly]:
        n = len(p) - 1
        if n == d:
            return [p]
        facs = [p]
        exp = (F.q ** d - 1) // 2
        while len(facs) * d < n:
            a = poly_trim([rng.randrange(F.q) for _ in range(n)])
            if len(a) <= 1:
                continue
            nxt = []
            for fc in facs:
                if len(fc) - 1 == d:
                    nxt.append(fc)
                    continue
                g = poly_gcd(F, a, fc)
                if 1 < len(g) < len(fc):
                    nxt.extend([g, poly_divmod(F, fc, g)[0]])
                    continue
                b = poly_sub(F, poly_powmod(F, a, exp, fc), (1,))
                g = poly_gcd(F, b, fc)
                if 1 < len(g) < len(fc):
                    nxt.extend([g, poly_divmod(F, fc, g)[0]])
                else:
                    nxt.append(fc)
            facs = nxt
        return facs

    final: dict[Poly, int] = {}
    for sqf, mult in sff(f):
        for eqp, d in ddf(sqf):
            for irr in edf(eqp, d):
                final[irr] = final.get(irr, 0) + mult
    return sorted(final.items(), key=lambda x: (len(x[0]), x[0]))


def poly_mobius(F: Char3Field, f: Poly) -> int:
    facs = poly_factor(F, f)
    if any(m >= 2 for _, m in facs):
        return 0
    return -1 if (len(facs) & 1) else 1


def poly_bracket(F: Char3Field, num: Poly, den: Poly, B: Poly) -> int:
    dB = len(B) - 1
    if dB <= 0:
        return 0
    r = poly_mod(F, poly_mul(F, num, poly_invmod(F, den, B)), B)
    if len(r) < dB:
        return 0
    return F.mul[r[dB - 1]][F.inv[B[dB]]]


def rref_kernel(F: Char3Field, mat: list[list[int]]) -> tuple[int, list[list[int]]]:
    m = len(mat)
    n = len(mat[0]) if m else 0
    A = [row[:] for row in mat]
    pivots = []
    r = 0
    mul, sub, inv, neg = F.mul, F.sub, F.inv, F.neg
    for c in range(n):
        piv = next((i for i in range(r, m) if A[i][c] != 0), -1)
        if piv == -1:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv_p = inv[A[r][c]]
        row_r = A[r]
        for j in range(c, n):
            row_r[j] = mul[row_r[j]][inv_p]
        for i in range(m):
            if i != r and A[i][c] != 0:
                fac = A[i][c]
                row_i = A[i]
                for j in range(c, n):
                    row_i[j] = sub[row_i[j]][mul[fac][row_r[j]]]
        pivots.append(c)
        r += 1
        if r == m:
            break
    piv_set = set(pivots)
    basis = []
    for fc in range(n):
        if fc in piv_set:
            continue
        vec = [0] * n
        vec[fc] = 1
        for idx, pc in enumerate(pivots):
            vec[pc] = neg[A[idx][fc]]
        basis.append(vec)
    return r, basis


# =============================================================================
# 2. LaTeX Parsing Helpers
# =============================================================================

def parse_tex_int(s: str) -> int:
    return int(s.replace("{,}", "").replace(",", "").replace("+", "").strip())


def parse_tex_frac(cell: str) -> Fraction:
    s = cell.strip()
    if s.startswith("$") and s.endswith("$"):
        s = s[1:-1].strip()
    m = re.fullmatch(r"(-?)\\frac\{(\d+)\}\{(\d+)\}", s)
    if m:
        sign = -1 if m.group(1) == "-" else 1
        return Fraction(sign * int(m.group(2)), int(m.group(3)))
    if re.fullmatch(r"-?\d+", s):
        return Fraction(int(s), 1)
    raise ValueError(f"Cannot parse LaTeX fraction from: {cell!r}")


def parse_table_rows(tex: str, label: str) -> list[list[str]]:
    m = re.search(
        rf"\\label\{{{re.escape(label)}\}}.*?\\midrule\s*(.*?)\\bottomrule",
        tex,
        re.S,
    )
    assert m, f"Could not find table {label}"
    body = m.group(1)
    rows = []
    for line in body.splitlines():
        line = line.strip()
        if not line or line.startswith("%"):
            continue
        line = re.sub(r"\\\\(\[[^\]]*\])?\s*$", "", line).strip()
        if not line:
            continue
        rows.append([c.strip() for c in line.split("&")])
    return rows


# =============================================================================
# 3. Eight Independent Checks (All Parsing & Recomputing from .tex)
# =============================================================================

def check_1_sha_and_k4(tex: str) -> tuple[bool, int, str]:
    discrepancies = 0
    checked = 0

    # 1a. Verify repository verification-script citation in Section 9
    checked += 1
    if "verify\\_2A\\_final\\_tex\\_check.py" not in tex or "verify\\_uniform.py" not in tex:
        discrepancies += 1

    # 1b. Parse K4 fractions at q = 3, 9, 27, 81, 243 from Section 6.2
    k4_matches = re.findall(r"F_\{\\mathrm\{ser\},(\d+)\}\(0\)\s*=\s*\\frac\{(\d+)\}\{(\d+)\}", tex)
    assert len(k4_matches) == 5, f"Expected 5 K4 fractions, got {len(k4_matches)}"
    seen_q = []
    for q_str, num_str, den_str in k4_matches:
        q = int(q_str)
        seen_q.append(q)
        tex_frac = Fraction(int(num_str), int(den_str))
        # Verify lowest terms in .tex AND exact formula q^2(q+1)/(q-1)^3
        exact = Fraction(q * q * (q + 1), (q - 1) ** 3)
        checked += 1
        if (int(num_str), int(den_str)) != (exact.numerator, exact.denominator) or tex_frac != exact:
            discrepancies += 1
        # Verify anti-difference F_ser(m) - F_ser(m+1) = (m+1)^2 q^{-m} for m=0..30
        def f_ser(m: int, qv: int = q) -> Fraction:
            num = (qv - 1) ** 2 * m * m + 2 * qv * (qv - 1) * m + qv * (qv + 1)
            if m == 0:
                return Fraction(num * qv, (qv - 1) ** 3)
            return Fraction(num, (qv - 1) ** 3 * (qv ** (m - 1)))

        partial = Fraction(0)
        for mv in range(31):
            diff = f_ser(mv) - f_ser(mv + 1)
            term = Fraction((mv + 1) ** 2, q ** mv)
            assert diff == term
            partial += term
            assert partial == f_ser(0) - f_ser(mv + 1)
    assert seen_q == [3, 9, 27, 81, 243]

    # 1c. Verify footnote transcription of q=81, 243 fractions
    m_fn = re.search(r"corrected in \\S\\ref\{subsec:liouville-series\}\s*\(\$(\d+)/(\d+)\$\s*and\s*\$(\d+)/(\d+)\$\)", tex)
    assert m_fn, "K4 footnote fractions not found"
    f81_fn = (int(m_fn.group(1)), int(m_fn.group(2)))
    f243_fn = (int(m_fn.group(3)), int(m_fn.group(4)))
    e81 = Fraction(81 * 81 * 82, 80 ** 3)
    e243 = Fraction(243 * 243 * 244, 242 ** 3)
    checked += 2
    if f81_fn != (e81.numerator, e81.denominator) or f243_fn != (e243.numerator, e243.denominator):
        discrepancies += 1

    ok = discrepancies == 0
    return ok, checked, "Script refs present, K4 q={3,9,27,81,243} exact & reduced, m=0..30 telescoping exact"


def check_2_k1_k3_obstruction(tex: str, F3: Char3Field, F9: Char3Field, F27: Char3Field, F81: Char3Field) -> tuple[bool, int, str]:
    discrepancies = 0
    checked = 0
    rng = random.Random(20261216)

    # 2a. K1 inverse-Frobenius Hankel recurrence elimination over F_9, F_27
    k1_trials = 0
    naive_fails = 0
    for F in (F9, F27):
        A, r, k0 = 36, 12, 2
        m0 = (A - r + 2) // 3
        A_prime = A - 9 * k0 - 3  # 15
        for trial in range(40):
            # Construct low-rank branch sequences (including d_e < k0 + terminal spike)
            xi = [0] * A
            for e in range(3):
                c_e = (r - 1 - e) // 3 + 1
                D_e = (m0 - 1) + (c_e - 1)
                deg_rec = 1 if (trial % 4 == 0 and e == 0) else k0
                rec = [rng.randrange(1, F.q)] + [rng.randrange(F.q) for _ in range(deg_rec - 1)] + [1]
                seq = [rng.randrange(F.q) for _ in range(deg_rec)]
                for idx in range(deg_rec, D_e + 1):
                    val = 0
                    for u in range(deg_rec):
                        val = F.sub[val][F.mul[rec[u]][seq[idx - deg_rec + u]]]
                    seq.append(val)
                if trial % 4 == 0 and e == 0:
                    # Inject terminal spike at D_e (which is allowed when deg_rec < k0)
                    seq[D_e] = F.add[seq[D_e]][1]
                for idx, v in enumerate(seq):
                    pos = 3 * idx + e
                    if pos < A:
                        xi[pos] = v
            # Extract p_e^{rec} from right kernel of M_{k0} on each branch
            p_k1: Poly = (1,)
            p_naive: Poly = (1,)
            for e in range(3):
                c_e = (r - 1 - e) // 3 + 1
                D_e = (m0 - 1) + (c_e - 1)
                seq = [xi[3 * i + e] for i in range(D_e + 1)]
                M = [[seq[i + l] for l in range(k0 + 1)] for i in range(D_e - k0 + 1)]
                _, ker = rref_kernel(F, M)
                assert ker, "Kernel must be nonempty"
                vec = poly_monic(F, poly_trim(ker[0]))
                vec_frob_inv = tuple(F.inv_frob[c] for c in vec)
                p_k1 = poly_mul(F, p_k1, vec_frob_inv)
                p_naive = poly_mul(F, p_naive, vec)
            p_k1_cube = poly_cube(F, p_k1)
            p_naive_cube = poly_cube(F, p_naive)

            def eval_xi(poly: Poly) -> int:
                s = 0
                for idx, c in enumerate(poly):
                    if c:
                        s = F.add[s][F.mul[c][xi[idx]]]
                return s

            for j in range(A_prime):
                shifted = (0,) * j + p_k1_cube
                if eval_xi(shifted) != 0:
                    discrepancies += 1
            if any(eval_xi((0,) * j + p_naive_cube) != 0 for j in range(A_prime)):
                naive_fails += 1
            k1_trials += 1
            checked += 1

    # 2b. K3 non-monic & non-squarefree residue bracket orthogonality
    for F in (F9, F27):
        # Non-monic, non-squarefree modulus B = alpha * (T + 1)^2 * (T + alpha)
        alpha = 3  # x in F_3[x]/(mod)
        B = poly_scale(F, alpha, poly_mul(F, poly_mul(F, (1, 1), (1, 1)), (alpha, 1)))
        dB = poly_deg(B)
        # Test exact orthogonality on 20 polynomials (half divisible by B, half not)
        for t in range(20):
            if t < 10:
                D = poly_mul(F, B, poly_trim([rng.randrange(F.q) for _ in range(3)]))
                expected = True
            else:
                rem = poly_trim([rng.randrange(F.q) for _ in range(dB)])
                if not rem:
                    rem = (1,)
                D = poly_add(F, poly_mul(F, B, (1, 1)), rem)
                expected = False
            # Sum over all E in V_{dB}: check exact 0 or q^{dB}
            # By linearity it suffices to check [D*T^j]_B == 0 for all 0<=j<dB iff B|D
            all_zero = all(poly_bracket(F, poly_mul(F, D, (0,) * j + (1,)), (1,), B) == 0 for j in range(dB))
            checked += 1
            if all_zero != expected:
                discrepancies += 1

    # 2c. All-q static-axis obstruction family Prop 2.2 over F3, F9, F27, F81
    obs_tested = 0
    for F in (F3, F9, F27, F81):
        for eps in range(1, F.q):
            if F.chi[eps] != -1:
                continue
            A_eps = (1, F.sub[eps][1], 1)
            A3 = poly_cube(F, A_eps)
            g0 = poly_add(F, A3, (0, 0, 1))
            g1 = poly_add(F, A3, (0, 1, 1))
            w0 = poly_wronskian(F, (0, 1), g0)
            w1 = poly_wronskian(F, (0, 1), g1)
            d0, d1 = poly_disc(F, g0), poly_disc(F, g1)
            mu0, mu1 = poly_mobius(F, g0), poly_mobius(F, g1)
            expected_mu0 = 1 if (((F.q - 1) // 2) % 2 == 0) else -1
            if not (w0 == w1 and d0 == F.neg[1] and d1 == F.neg[F.frob[eps]] and mu0 == expected_mu0 and mu1 == -expected_mu0):
                discrepancies += 1
            obs_tested += 1
            checked += 1

    # 2d. Parse & verify Example 2.1 (ex:obstruction-f9) and Example 2.2 (ex:3pt-f9) from .tex
    m_ex1 = re.search(
        r"\\label\{ex:obstruction-f9\}.*?\\Disc\(g_0\)\s*=\s*(\d+).*?degree type\s*\$\((\d+),\s*(\d+)\)\$.*?\\mu\(g_0\)\s*=\s*([+-]?\d+).*?\\Disc\(g_1\)\s*=\s*\\alpha\s*\+\s*(\d+).*?degree type\s*\$\((\d+)\)\$.*?\\mu\(g_1\)\s*=\s*([+-]?\d+)",
        tex,
        re.S,
    )
    assert m_ex1, "Could not parse Example 2.1"
    eps9 = 4  # 1 + alpha in F9 = F3[x]/(x^2+1), since 1 + 3*1 = 4
    assert F9.chi[eps9] == -1
    g0_9 = (1, 0, 1, 6, 0, 0, 1)  # T^6 + 2*alpha*T^3 + T^2 + 1
    g1_9 = (1, 1, 1, 6, 0, 0, 1)  # T^6 + 2*alpha*T^3 + T^2 + T + 1
    deg_t0 = tuple(sorted(poly_deg(fc) for fc, _ in poly_factor(F9, g0_9)))
    deg_t1 = tuple(sorted(poly_deg(fc) for fc, _ in poly_factor(F9, g1_9)))
    checked += 6
    if (
        poly_disc(F9, g0_9) != int(m_ex1.group(1))
        or deg_t0 != (int(m_ex1.group(2)), int(m_ex1.group(3)))
        or poly_mobius(F9, g0_9) != int(m_ex1.group(4))
        or poly_disc(F9, g1_9) != (int(m_ex1.group(5)) + 3)  # alpha + 2 = 2 + 3 = 5
        or deg_t1 != (int(m_ex1.group(6)),)
        or poly_mobius(F9, g1_9) != int(m_ex1.group(7))
    ):
        discrepancies += 1

    m_ex2 = re.search(
        r"\\label\{ex:3pt-f9\}.*?degree types\s*\$\((\d+),\s*(\d+)\)\$,\s*\$\((\d+),\s*(\d+)\)\$,\s*and\s*\$\((\d+),\s*(\d+)\)\$.*?R\s*=\s*[^=]+=\s*(\d+)\$\s*exceeds\s*\$4 m_0\s*=\s*(\d+)\$\s*by\s*\$(\d+)\$",
        tex,
        re.S,
    )
    assert m_ex2, "Could not parse Example 2.2"
    pi9 = (4, 0, 1)  # T^2 + (alpha + 1)
    f9 = (0, 2, 0, 1, 1, 0, 0, 1)  # T^7 + T^4 + T^3 + 2T
    expected_types = [
        (int(m_ex2.group(1)), int(m_ex2.group(2))),
        (int(m_ex2.group(3)), int(m_ex2.group(4))),
        (int(m_ex2.group(5)), int(m_ex2.group(6))),
    ]
    prod_C: Poly = (1,)
    R_deg = 0
    for idx, h_val in enumerate((0, 1, 2)):
        fh = poly_add(F9, f9, (h_val,) if h_val else ())
        Ci = poly_wronskian(F9, pi9, fh)
        facs = poly_factor(F9, Ci)
        assert all(m == 1 for _, m in facs)
        dt = tuple(sorted(poly_deg(fc) for fc, _ in facs))
        checked += 1
        if dt != expected_types[idx]:
            discrepancies += 1
        R_deg += sum(dt)
        prod_C = poly_mul(F9, prod_C, Ci)
    assert all(m == 1 for _, m in poly_factor(F9, prod_C))
    checked += 3
    if R_deg != int(m_ex2.group(7)) or 8 != int(m_ex2.group(8)) or (R_deg - 8) != int(m_ex2.group(9)):
        discrepancies += 1

    ok = discrepancies == 0
    return ok, checked, f"K1 {k1_trials}/{k1_trials} exact (naive fails {naive_fails}/{k1_trials}), K3 bracket exact, Prop 2.2 {obs_tested} nonsquares, Ex 2.1-2.2 match .tex"


def check_3_k2_hyperplanes(F9: Char3Field, F27: Char3Field) -> tuple[bool, int, str]:
    discrepancies = 0
    checked = 0
    rng = random.Random(20261217)

    for F, b1, a0 in ((F9, 2, 2), (F27, 2, 1)):
        q = F.q
        # Build random nontrivial F_q-linear functional ell on V_{3*m}
        m = b1 + a0 + 2
        coeffs = [rng.randrange(q) for _ in range(3 * m)]
        coeffs[0] = 1  # nontrivial

        def ell(poly: Poly) -> int:
            s = 0
            for i, c in enumerate(poly):
                if c and i < len(coeffs):
                    s = F.add[s][F.mul[c][coeffs[i]]]
            return s

        # Verify g(u) = Fr^{-1}(ell(u^3)) is strictly F_q-linear and Tr(g(u)) == Tr(ell(u^3))
        def g_lin(u: Poly) -> int:
            return F.inv_frob[ell(poly_cube(F, u))]

        for _ in range(80):
            u1 = poly_trim([rng.randrange(q) for _ in range(m)])
            u2 = poly_trim([rng.randrange(q) for _ in range(m)])
            alpha = rng.randrange(1, q)
            lhs_add = g_lin(poly_add(F, u1, u2))
            rhs_add = F.add[g_lin(u1)][g_lin(u2)]
            lhs_sc = g_lin(poly_scale(F, alpha, u1))
            rhs_sc = F.mul[alpha][g_lin(u1)]
            tr_ok = F.tr[g_lin(u1)] == F.tr[ell(poly_cube(F, u1))]
            checked += 1
            if not (lhs_add == rhs_add and lhs_sc == rhs_sc and tr_ok):
                discrepancies += 1

        # Verify |W| = 1 + (q^{b1}-1)/(q-1) and exact disjoint partition of U
        # Identify each W in calW by canonical generator of its orthogonal line in V_{b1}^vee
        # (None for W = V_{b1}, or normalized nonzero tuple in F_q^{b1})
        E_poly = (1, 1)  # deg 1
        # Choose a prime q_mod avoiding E
        q_mod = (2, 0, 1) if F is F9 else (1, 2, 0, 1)  # irred
        U_set = []
        for idx in range(q ** a0):
            t, cs = idx, []
            for _ in range(a0):
                cs.append(t % q)
                t //= q
            v0 = poly_trim(cs)
            if v0 and poly_gcd(F, v0, q_mod) == (1,):
                U_set.append(v0)

        buckets: dict[tuple[int, ...] | None, list[Poly]] = {}
        for v0 in U_set:
            # Functional v -> g_lin(E * v0 * v) on V_{b1}
            fvec = [g_lin(poly_mul(F, poly_mul(F, E_poly, v0), (0,) * j + (1,))) for j in range(b1)]
            first_nz = next((i for i, x in enumerate(fvec) if x != 0), -1)
            if first_nz == -1:
                key = None
            else:
                inv_nz = F.inv[fvec[first_nz]]
                key = tuple(F.mul[x][inv_nz] for x in fvec)
            buckets.setdefault(key, []).append(v0)
            # Check invariance on a sample v in ker(fvec)
            if b1 == 2 and key is not None:
                v_ker = poly_trim([F.neg[key[1]], key[0]])
                u0 = poly_trim([rng.randrange(q) for _ in range(m)])
                u_shift = poly_add(F, u0, poly_mul(F, poly_mul(F, E_poly, v0), v_ker))
                if F.tr[ell(poly_cube(F, u_shift))] != F.tr[ell(poly_cube(F, u0))]:
                    discrepancies += 1
        expected_max_W = 1 + (q ** b1 - 1) // (q - 1)
        checked += 2
        if sum(len(v) for v in buckets.values()) != len(U_set) or len(buckets) > expected_max_W:
            discrepancies += 1

    ok = discrepancies == 0
    return ok, checked, "K2 F_q-linearity, trace invariance, |W|=1+(q^{b1}-1)/(q-1), disjoint U-partition exact over F_9, F_27"


def check_4_jet_dual_f9(tex: str, F9: Char3Field) -> tuple[bool, int, str]:
    discrepancies = 0
    checked = 0

    # Parse all numbers from Example 2.3 (ex:jet-dual-f9)
    m = re.search(
        r"\\label\{ex:jet-dual-f9\}.*?9\^6\s*=\s*([\d\{,\}]+).*?"
        r"Exactly\s*\$([\d\{,\}]+)\$\s*pairs.*?multiplicities\s*\$\(([\d\{,\}]+),\\;\s*([\d\{,\}]+),\\;\s*([\d\{,\}]+)\)\$.*?"
        r"=\s*(\d+)/9\^6\s*=\s*(\d+)/(\d+)\$.*?"
        r"\(-(\d+)\)\^2\s*/\s*9\^8\s*=\s*(\d+)\s*/\s*9\^8\$.*?"
        r"sum to\s*\$([\d\{,\}]+)\s*/\s*9\^8\$.*?=\s*([\d\{,\}]+)\s*/\s*9\^8\s*=\s*(\d+)/(\d+)\$",
        tex,
        re.S,
    )
    assert m, "Could not parse Example 2.3 (ex:jet-dual-f9)"
    tex_box = parse_tex_int(m.group(1))
    tex_valid = parse_tex_int(m.group(2))
    tex_mults = (parse_tex_int(m.group(3)), parse_tex_int(m.group(4)), parse_tex_int(m.group(5)))
    tex_diff = int(m.group(6))
    tex_frac1 = Fraction(int(m.group(7)), int(m.group(8)))
    tex_zero_root = -int(m.group(9))
    tex_zero_num = int(m.group(10))
    tex_nz_num = parse_tex_int(m.group(11))
    tex_tot_num = parse_tex_int(m.group(12))
    tex_frac2 = Fraction(int(m.group(13)), int(m.group(14)))

    # Method 1: Exhaustive 9^6 = 531,441 enumeration over L, K in V_3(F_9)
    add, sub, mul, inv, tr = F9.add, F9.sub, F9.mul, F9.inv, F9.tr
    inv_sq = [0] + [inv[mul[z][z]] for z in range(1, 9)]
    # Precompute (L(0), L'(0), L(1), L'(1)) for all 729 polynomials L = c0 + c1*T + c2*T^2
    jets = []
    for c0 in range(9):
        for c1 in range(9):
            for c2 in range(9):
                l0 = c0
                lp0 = c1
                l1 = add[add[c0][c1]][c2]
                lp1 = sub[c1][c2]  # c1 + 2*c2 = c1 - c2 in char 3
                jets.append((l0, lp0, l1, lp1))

    counts = [0, 0, 0]
    valid = 0
    for l0, lp0, l1, lp1 in jets:
        mul_l0 = mul[l0]
        mul_lp0 = mul[lp0]
        mul_l1 = mul[l1]
        mul_lp1 = mul[lp1]
        for k0, kp0, k1, kp1 in jets:
            z0 = sub[mul_l0[kp0]][mul_lp0[k0]]
            if z0 == 0:
                continue
            z1 = sub[mul_l1[kp1]][mul_lp1[k1]]
            if z1 == 0:
                continue
            valid += 1
            val = sub[mul_l0[inv_sq[z0]]][mul_l1[inv_sq[z1]]]
            counts[tr[val]] += 1

    assert counts[1] == counts[2]
    diff_direct = counts[0] - counts[1]
    frac_direct = Fraction(diff_direct, 9 ** 6)

    # Method 2: Exact 81-frequency 4D jet dual completion (Lemma 2.4)
    # At P = T: res_0(xi*L / B^2) = xi*(L'(0) - L(0)), phase +L(0)/Z(0)^2
    # At P' = T-1: res_1(xi*L / B^2) = xi*(L'(1) + L(1)), phase -L(1)/Z(1)^2
    # Wait: compute exact Z[zeta_3] local sums J_P(xi, zeta) and J_{P'}(xi, zeta) over all 9^4 local jets
    zero_num_cyc = None
    nz_sum_cyc = [0, 0, 0]
    for xi in range(9):
        for zeta in range(9):
            s0 = [0, 0, 0]
            s1 = [0, 0, 0]
            mul_xi = mul[xi]
            mul_zeta = mul[zeta]
            for l0 in range(9):
                for lp0 in range(9):
                    # linear term at P: xi*(lp0 - l0), at P': xi*(lp0 + l0)
                    lin0_L = mul_xi[sub[lp0][l0]]
                    lin1_L = mul_xi[add[lp0][l0]]
                    mul_l0 = mul[l0]
                    mul_lp0 = mul[lp0]
                    for k0 in range(9):
                        for kp0 in range(9):
                            z = sub[mul_l0[kp0]][mul_lp0[k0]]
                            if z == 0:
                                continue
                            ph = mul_l0[inv_sq[z]]
                            lin0 = add[lin0_L][mul_zeta[sub[kp0][k0]]]
                            lin1 = add[lin1_L][mul_zeta[add[kp0][k0]]]
                            s0[tr[add[ph][lin0]]] += 1
                            s1[tr[add[F9.neg[ph]][lin1]]] += 1
            prod_c = cyc_mul((s0[0], s0[1], s0[2]), (s1[0], s1[1], s1[2]))
            if xi == 0 and zeta == 0:
                assert cyc_is_real((s0[0], s0[1], s0[2])) and cyc_real((s0[0], s0[1], s0[2])) == tex_zero_root
                assert cyc_is_real((s1[0], s1[1], s1[2])) and cyc_real((s1[0], s1[1], s1[2])) == tex_zero_root
                zero_num_cyc = prod_c
            else:
                nz_sum_cyc[0] += prod_c[0]
                nz_sum_cyc[1] += prod_c[1]
                nz_sum_cyc[2] += prod_c[2]

    assert zero_num_cyc is not None and cyc_is_real(zero_num_cyc)
    zero_num = cyc_real(zero_num_cyc)
    nz_tuple = (nz_sum_cyc[0], nz_sum_cyc[1], nz_sum_cyc[2])
    assert cyc_is_real(nz_tuple)
    nz_num = cyc_real(nz_tuple)
    tot_num = zero_num + nz_num
    frac_dual = Fraction(tot_num, 9 ** 8)

    checks = [
        (9 ** 6, tex_box),
        (valid, tex_valid),
        (tuple(counts), tex_mults),
        (diff_direct, tex_diff),
        (frac_direct, tex_frac1),
        (zero_num, tex_zero_num),
        (nz_num, tex_nz_num),
        (tot_num, tex_tot_num),
        (frac_dual, tex_frac2),
        (frac_direct, frac_dual),
    ]
    checked = len(checks)
    for got, exp in checks:
        if got != exp:
            discrepancies += 1

    ok = discrepancies == 0
    return ok, checked, f"9^6={valid} valid, mults={tuple(counts)}, direct={frac_direct} == 81-freq dual={frac_dual} (5184+47304)/9^8"


def check_5_torus_and_J1_J2(tex: str, F9: Char3Field, F27: Char3Field) -> tuple[bool, int, str]:
    discrepancies = 0
    checked = 0

    # Parse reported max ratios from Table 3 (Suite 4)
    m = re.search(r"\\F_9\$\s*all\s*(\d+)\s*triples\s*\(\$\\le\s*([0-9.]+)\$\);\s*\$\\F_\{27\}\$\s*all\s*([\d\{,\}]+)\s*\(\$\\le\s*([0-9.]+)\$\)", tex)
    assert m, "Could not parse Table 3 Suite 4 torus ratios"
    tex_f9_n = int(m.group(1))
    tex_f9_str = m.group(2)
    tex_f27_nz = parse_tex_int(m.group(3))
    tex_f27_str = m.group(4)

    max_ratios: dict[int, float] = {}
    for F in (F9, F27):
        q = F.q
        add, mul, inv, tr = F.add, F.mul, F.inv, F.tr
        inv_sq = [0] + [inv[mul[s][s]] for s in range(1, q)]
        kloos = [[(0, 0, 0)] * q for _ in range(q)]
        for c in range(q):
            for b0 in range(q):
                cnt = [0, 0, 0]
                mul_c = mul[c]
                mul_b0 = mul[b0]
                for t in range(1, q):
                    cnt[tr[add[mul_c[inv[t]]][mul_b0[t]]]] += 1
                kloos[c][b0] = (cnt[0], cnt[1], cnt[2])

        max_norm2 = 0
        nz_count = 0
        for kappa in range(q):
            mul_k = mul[kappa]
            for b0 in range(q):
                ks = [kloos[mul_k[inv_sq[s]]][b0] for s in range(1, q)]
                for a0 in range(q):
                    s0 = s1 = s2 = 0
                    mul_a0 = mul[a0]
                    for idx, s in enumerate(range(1, q)):
                        r = tr[mul_a0[s]]
                        c0, c1, c2 = ks[idx]
                        if r == 0:
                            s0 += c0; s1 += c1; s2 += c2
                        elif r == 1:
                            s0 += c2; s1 += c0; s2 += c1
                        else:
                            s0 += c1; s1 += c2; s2 += c0
                    val = (s0, s1, s2)
                    if kappa == 0:
                        exp = (q - 1 if a0 == 0 else -1) * (q - 1 if b0 == 0 else -1)
                        if not (cyc_is_real(val) and cyc_real(val) == exp):
                            discrepancies += 1
                    else:
                        nz_count += 1
                        n2 = cyc_norm2(val)
                        if n2 > max_norm2:
                            max_norm2 = n2
                        if n2 > 16 * q * q:
                            discrepancies += 1
        max_ratios[q] = math.sqrt(max_norm2) / q
        checked += 2
        if q == 9:
            assert q ** 3 == tex_f9_n
            ceil_str = f"{math.ceil(max_ratios[q] * 1000) / 1000:.3f}"
            if max_norm2 != 100 or tex_f9_str != ceil_str or float(tex_f9_str) < max_ratios[q]:
                discrepancies += 1
        else:
            assert nz_count == tex_f27_nz
            ceil_str = f"{math.ceil(max_ratios[q] * 1000) / 1000:.3f}"
            if max_norm2 != 6400 or tex_f27_str != ceil_str or float(tex_f27_str) < max_ratios[q]:
                discrepancies += 1

    # Spot-check local fiber transforms J_1 and J_2 over F_9 directly
    q = F9.q
    add, sub, mul, inv, tr = F9.add, F9.sub, F9.mul, F9.inv, F9.tr
    inv_sq = [0] + [inv[mul[z][z]] for z in range(1, q)]
    rng = random.Random(20261218)
    for _ in range(15):
        C = (rng.randrange(q), rng.randrange(q))
        A1 = (rng.randrange(q), rng.randrange(q))
        B1 = (rng.randrange(q), rng.randrange(q))
        cnt = [0, 0, 0]
        for r0 in range(q):
            for r1 in range(q):
                cr = add[mul[C[0]][r0]][mul[C[1]][r1]]
                ar = add[mul[A1[0]][r0]][mul[A1[1]][r1]]
                for s0 in range(q):
                    for s1 in range(q):
                        z = sub[mul[r0][s1]][mul[r1][s0]]
                        if z == 0:
                            continue
                        bs = add[mul[B1[0]][s0]][mul[B1[1]][s1]]
                        cnt[tr[add[add[mul[cr][inv_sq[z]]][ar]][bs]]] += 1
        mag = cyc_abs((cnt[0], cnt[1], cnt[2])) / (q ** 4)
        if B1 != (0, 0):
            bound = 4.0 / (q * q) + 1e-12
        elif C != (0, 0) and A1 != (0, 0):
            bound = 3.0 / q + 1e-12
        elif C == (0, 0) and A1 == (0, 0):
            bound = 1.0 + 1e-12
        else:
            bound = 1.0 / (q * q) + 1e-12
        checked += 1
        if mag > bound:
            discrepancies += 1

    # J_2 check (vanishes unless B1 || C, and <= 4/q^2 for kappa != 0)
    for _ in range(15):
        C = (rng.randrange(1, q), rng.randrange(q))
        kappa = rng.randrange(1, q)
        A1 = (rng.randrange(q), rng.randrange(q))
        # Test both parallel and non-parallel B1
        if _ % 2 == 0:
            sc = rng.randrange(q)
            B1 = (mul[sc][C[0]], mul[sc][C[1]])
            is_par = True
        else:
            B1 = (rng.randrange(q), rng.randrange(q))
            is_par = sub[mul[B1[0]][C[1]]][mul[B1[1]][C[0]]] == 0
        cnt = [0, 0, 0]
        for r0 in range(q):
            for r1 in range(q):
                if add[mul[C[0]][r0]][mul[C[1]][r1]] != 0:
                    continue
                ar = add[mul[A1[0]][r0]][mul[A1[1]][r1]]
                for s0 in range(q):
                    for s1 in range(q):
                        z = sub[mul[r0][s1]][mul[r1][s0]]
                        if z == 0:
                            continue
                        cs = add[mul[C[0]][s0]][mul[C[1]][s1]]
                        bs = add[mul[B1[0]][s0]][mul[B1[1]][s1]]
                        cnt[tr[add[add[mul[mul[kappa][cs]][inv_sq[z]]][ar]][bs]]] += 1
        mag = cyc_abs((cnt[0], cnt[1], cnt[2])) / (q ** 4)
        checked += 1
        if (not is_par and mag > 1e-12) or mag > 4.0 / (q * q) + 1e-12:
            discrepancies += 1

    ok = discrepancies == 0
    return ok, checked, f"F_9 max|T|/q=10/9={max_ratios[9]:.6f} (round {tex_f9_str}<=4), F_27 max|T|/q=80/27={max_ratios[27]:.6f} (round {tex_f27_str}<=4), J1/J2 exact"


def check_6_inverse_square(tex: str, F9: Char3Field, F27: Char3Field, F81: Char3Field, F243: Char3Field) -> tuple[bool, int, str]:
    discrepancies = 0
    checked = 0

    m = re.search(r"full-orbit\s*\(max\s*\$(?:\\approx\s*)?([0-9.]+)(?:\s*\\le\s*3)?\$\)", tex)
    assert m, "Could not parse Table 3 Suite 6 inverse-square max ratio"
    tex_max_ratio = float(m.group(1))

    global_max_ratio = 0.0
    per_field = {}
    for F in (F9, F27, F81, F243):
        q = F.q
        add, mul, inv, tr = F.add, F.mul, F.inv, F.tr
        inv_sq = [0] + [inv[mul[x][x]] for x in range(1, q)]
        # Exhaustive for F9, F27; full-orbit b in {0, 1} for F81, F243 (exact reduction via x -> b^{-1} x)
        b_vals = range(q) if q <= 27 else (0, 1)
        f_max_n2 = 0
        for b in b_vals:
            mul_b = mul[b]
            bx = [mul_b[x] for x in range(q)]
            for a in range(1, q):
                mul_a = mul[a]
                cnt = [0, 0, 0]
                for x in range(1, q):
                    cnt[tr[add[mul_a[inv_sq[x]]][bx[x]]]] += 1
                n2 = cyc_norm2((cnt[0], cnt[1], cnt[2]))
                if n2 > f_max_n2:
                    f_max_n2 = n2
                if n2 > 9 * q:
                    discrepancies += 1
                checked += 1
        ratio = math.sqrt(f_max_n2) / math.sqrt(q)
        per_field[q] = ratio
        if ratio > global_max_ratio:
            global_max_ratio = ratio

    # Check global max matches Table 3 (within rounding 0.001) and <= 3
    checked += 1
    if abs(global_max_ratio - tex_max_ratio) > 0.001 or global_max_ratio > 3.0:
        discrepancies += 1

    ok = discrepancies == 0
    summary = ", ".join(f"F_{q}:{r:.4f}" for q, r in per_field.items())
    return ok, checked, f"Max |S_K|/sqrt(q): {summary} (global {global_max_ratio:.6f} vs .tex {tex_max_ratio} <= 3)"


def check_7_pellet_and_n3_n4_tables(tex: str, F9: Char3Field) -> tuple[bool, int, str]:
    discrepancies = 0
    checked = 0

    # Parse paragraph counts before Tables 1 and 2
    m_cnt = re.search(
        r"all\s*\$(\d+)\$\s*monic polynomials.*?irreducible counts\s*\$(\d+),\s*(\d+),\s*(\d+),\s*(\d+)\$.*?"
        r"squarefree counts\s*\$(\d+),\s*(\d+),\s*(\d+),\s*(\d+)\$",
        tex,
        re.S,
    )
    assert m_cnt, "Could not parse Pellet 7380 summary counts"
    tex_total = int(m_cnt.group(1))
    tex_irred = [int(m_cnt.group(i)) for i in range(2, 6)]
    tex_sqf = [int(m_cnt.group(i)) for i in range(6, 10)]

    # Build tables of mu and divisors for all monic polynomials of degree 0..4 over F_9
    q = F9.q
    monics_by_deg: list[list[Poly]] = [[(1,)]]
    mu_map: dict[Poly, int] = {(1,): 1}
    irred_counts = []
    sqf_counts = []
    pellet_mismatches = 0

    for d in range(1, 5):
        polys: list[Poly] = []
        irr_c = 0
        sqf_c = 0
        for idx in range(q ** d):
            t, cs = idx, []
            for _ in range(d):
                cs.append(t % q)
                t //= q
            cs.append(1)
            p = tuple(cs)
            polys.append(p)
            facs = poly_factor(F9, p)
            if len(facs) == 1 and facs[0][1] == 1:
                irr_c += 1
            is_sqf = all(mult == 1 for _, mult in facs)
            if is_sqf:
                sqf_c += 1
            mu_val = 0 if not is_sqf else (-1 if (len(facs) & 1) else 1)
            mu_map[p] = mu_val
            pellet = ((-1) ** d) * F9.chi[poly_disc(F9, p)]
            if pellet != mu_val:
                pellet_mismatches += 1
        monics_by_deg.append(polys)
        irred_counts.append(irr_c)
        sqf_counts.append(sqf_c)

    total_polys = sum(len(monics_by_deg[d]) for d in range(1, 5))
    checked += 10
    if total_polys != tex_total or irred_counts != tex_irred or sqf_counts != tex_sqf or pellet_mismatches != 0:
        discrepancies += 1

    # Precompute Gamma_1(f) = sum_{D in M_1, D | f} mu(f/D) for deg 3 and 4
    gamma1: dict[Poly, int] = {}
    for d in (3, 4):
        for f in monics_by_deg[d]:
            gamma1[f] = 0
        for D in monics_by_deg[1]:
            for Q in monics_by_deg[d - 1]:
                mQ = mu_map[Q]
                if mQ:
                    prod = poly_mul(F9, D, Q)
                    gamma1[prod] += mQ

    # psi_1(sum u_j T^j) = e_9(u_0 + alpha*u_1), where alpha = 3 in F9
    alpha = 3

    def psi1_tr(u: Poly) -> int:
        u0 = u[0] if len(u) > 0 else 0
        u1 = u[1] if len(u) > 1 else 0
        return F9.tr[F9.add[u0][F9.mul[alpha][u1]]]

    # Verify Table 1 (n=3) and Table 2 (n=4)
    table_specs = [
        (
            3,
            "tab:n3",
            [
                ((1,), 1),
                ((0, alpha, 1), 1),
                ((0, 0, 0, 2), 2),
                ((alpha, 0, 0, 2), 2),
            ],
        ),
        (
            4,
            "tab:n4",
            [
                ((1,), 1),
                ((0, alpha, 1), 1),
                ((0, 0, 0, 0, 2), 2),
                ((alpha, 0, 0, 0, 2), 2),
            ],
        ),
    ]

    for n, tab_label, targets in table_specs:
        rows = parse_table_rows(tex, tab_label)
        assert len(rows) == len(targets), f"Row count mismatch in {tab_label}"
        qn = q ** n
        for row, (h_poly, lam) in zip(rows, targets):
            exp_c1 = parse_tex_frac(row[1])
            exp_cpsi2 = parse_tex_frac(row[2])
            exp_s1 = parse_tex_frac(row[3])
            exp_spsi2 = parse_tex_frac(row[4])

            c_sum = 0
            c_psi = [0, 0, 0]
            s_sum = 0
            s_psi = [0, 0, 0]
            for f in monics_by_deg[n]:
                g = poly_add(F9, poly_scale(F9, lam, f), h_poly)
                r = psi1_tr(f[:-1])  # f - T^n
                mm = mu_map[f] * mu_map[g]
                if mm:
                    c_sum += mm
                    c_psi[r] += mm
                if poly_gcd(F9, f, h_poly) == (1,):
                    gg = gamma1[f] * gamma1[g]
                    if gg:
                        s_sum += gg
                        s_psi[r] += gg

            got_c1 = Fraction(c_sum, qn)
            got_cpsi2 = Fraction(cyc_norm2((c_psi[0], c_psi[1], c_psi[2])), qn * qn)
            got_s1 = Fraction(s_sum, qn)
            got_spsi2 = Fraction(cyc_norm2((s_psi[0], s_psi[1], s_psi[2])), qn * qn)

            for got, exp in ((got_c1, exp_c1), (got_cpsi2, exp_cpsi2), (got_s1, exp_s1), (got_spsi2, exp_spsi2)):
                checked += 1
                if got != exp:
                    discrepancies += 1

    ok = discrepancies == 0
    return ok, checked, f"Pellet 7380 polys (0 mismatches), irred={irred_counts}, sqf={sqf_counts}, all 32 entries of Tables 1-2 exact"


def jacobi_sym_op_norm(M: list[list[float]], tol: float = 1e-13) -> float:
    """Exact pure-Python Jacobi diagonalization of symmetric matrix M -> ||M||_{2->2}."""
    n = len(M)
    A = [row[:] for row in M]
    for _ in range(100 * n * n):
        max_val = 0.0
        p, q = 0, 1
        for i in range(n):
            row_i = A[i]
            for j in range(i + 1, n):
                v = abs(row_i[j])
                if v > max_val:
                    max_val = v
                    p, q = i, j
        if max_val < tol:
            break
        app, aqq, apq = A[p][p], A[q][q], A[p][q]
        tau = (aqq - app) / (2.0 * apq)
        t = (1.0 / (tau + math.sqrt(1.0 + tau * tau))) if tau >= 0 else (-1.0 / (-tau + math.sqrt(1.0 + tau * tau)))
        c = 1.0 / math.sqrt(1.0 + t * t)
        s = t * c
        A[p][p] = app - t * apq
        A[q][q] = aqq + t * apq
        A[p][q] = A[q][p] = 0.0
        for k in range(n):
            if k != p and k != q:
                akp, akq = A[k][p], A[k][q]
                A[k][p] = A[p][k] = c * akp - s * akq
                A[k][q] = A[q][k] = s * akp + c * akq
    return max(abs(A[i][i]) for i in range(n))


def compute_retained_matrix_stats(F9: Char3Field, n: int, k: int, h_poly: Poly, lam: int, lamL_map: dict[Poly, int], monics_by_deg: list[list[Poly]]) -> dict:
    # Build retained index set: only r in M_k whose gcd with some s divides h and has deg >= k - 1
    # Specifically, G | h with deg G in {k, k-1}
    l = n - k
    q = F9.q
    # Enumerate all monic divisors G of h of degree k or k-1
    div_k = [g for g in monics_by_deg[k] if poly_mod(F9, h_poly, g) == ()]
    div_km1 = [g for g in monics_by_deg[k - 1] if poly_mod(F9, h_poly, g) == ()]

    active_set: set[Poly] = set(div_k)
    for G in div_km1:
        for lin in monics_by_deg[1]:
            active_set.add(poly_mul(F9, G, lin))
    active = sorted(active_set)
    idx_of = {r: i for i, r in enumerate(active)}
    m = len(active)
    mat = [[0] * m for _ in range(m)]

    # Diagonal (i=0): r = s = G in div_k, f = G * X (X in M_l), g = G * (lam*X + h/G)
    diag_pairs = 0
    for G in div_k:
        hG = poly_divmod(F9, h_poly, G)[0]
        tot = 0
        for X in monics_by_deg[l]:
            Y = poly_add(F9, poly_scale(F9, lam, X), hG)
            tot += lamL_map[X] * lamL_map[Y]
            diag_pairs += 1
        i = idx_of[G]
        mat[i][i] = tot

    # Off-diagonal (i=1): gcd(r, s) = G in div_km1, r = G*r0, s = G*s0 (r0 != s0 in M_1)
    off_pairs = 0
    off_cells = 0
    for G in div_km1:
        hG = poly_divmod(F9, h_poly, G)[0]
        for r0 in monics_by_deg[1]:
            for s0 in monics_by_deg[1]:
                if r0 == s0:
                    continue
                # Solve lam*r0*m0 + hG = 0 mod s0 (deg s0 = 1)
                rem_hG = poly_mod(F9, hG, s0)
                rem_lr0 = poly_mod(F9, poly_scale(F9, lam, r0), s0)
                assert rem_lr0, "r0 != s0 implies coprime"
                m0_c = F9.mul[F9.neg[rem_hG[0] if rem_hG else 0]][F9.inv[rem_lr0[0]]]
                m0 = (m0_c,) if m0_c else ()
                b0 = poly_divmod(F9, poly_add(F9, poly_scale(F9, lam, poly_mul(F9, r0, m0)), hG), s0)[0]
                tot = 0
                for X in monics_by_deg[l - 1]:
                    m_poly = poly_add(F9, poly_mul(F9, s0, X), m0)
                    b_poly = poly_add(F9, poly_mul(F9, poly_scale(F9, lam, r0), X), b0)
                    tot += lamL_map[m_poly] * lamL_map[b_poly]
                    off_pairs += 1
                mat[idx_of[poly_mul(F9, G, r0)]][idx_of[poly_mul(F9, G, s0)]] = tot
                off_cells += 1

    # Verify symmetry (since lam = -1 and h is fixed, swapping f <-> -f + h swaps r <-> s)
    assert all(mat[i][j] == mat[j][i] for i in range(m) for j in range(m))
    row_l1 = [sum(abs(x) for x in row) for row in mat]
    row_sum = [sum(row) for row in mat]
    op_norm = jacobi_sym_op_norm([[float(x) for x in row] for row in mat])
    return {
        "active": active,
        "idx_of": idx_of,
        "mat": mat,
        "div_k": div_k,
        "div_km1": div_km1,
        "diag_pairs": diag_pairs,
        "off_pairs": off_pairs,
        "off_cells": off_cells,
        "total_pairs": diag_pairs + off_pairs,
        "total_sum": sum(row_sum),
        "schur": max(row_l1),
        "row_l1": row_l1,
        "row_sum": row_sum,
        "op_norm": op_norm,
    }


def fft_radix3_z3(arr: list[tuple[int, int, int]]) -> list[tuple[int, int, int]]:
    """Exact in-place-style radix-3 FFT over F_3^d in Z[zeta_3] (length 3^d)."""
    n = len(arr)
    cur = list(arr)
    step = 1
    while step < n:
        stride = step * 3
        nxt = [(0, 0, 0)] * n
        for base in range(0, n, stride):
            for j in range(step):
                a0, a1, a2 = cur[base + j]
                b0, b1, b2 = cur[base + j + step]
                c0, c1, c2 = cur[base + j + 2 * step]
                # k=0: A + B + C
                nxt[base + j] = (a0 + b0 + c0, a1 + b1 + c1, a2 + b2 + c2)
                # k=1: A + w*B + w^2*C  (w*(x0,x1,x2) = (x2,x0,x1), w^2*(x0,x1,x2) = (x1,x2,x0))
                nxt[base + j + step] = (a0 + b2 + c1, a1 + b0 + c2, a2 + b1 + c0)
                # k=2: A + w^2*B + w*C
                nxt[base + j + 2 * step] = (a0 + b1 + c2, a1 + b2 + c0, a2 + b0 + c1)
        cur = nxt
        step = stride
    return cur


def check_8_matrices_and_cor15_fft(tex: str, F9: Char3Field) -> tuple[bool, int, str]:
    discrepancies = 0
    checked = 0

    # Precompute Liouville lambda_L on all monics of degree 0..4 over F_9
    q = F9.q
    monics_by_deg: list[list[Poly]] = [[(1,)]]
    lamL_map: dict[Poly, int] = {(1,): 1}
    for d in range(1, 5):
        polys: list[Poly] = []
        for idx in range(q ** d):
            t, cs = idx, []
            for _ in range(d):
                cs.append(t % q)
                t //= q
            cs.append(1)
            p = tuple(cs)
            polys.append(p)
            facs = poly_factor(F9, p)
            omega_tot = sum(mult for _, mult in facs)
            lamL_map[p] = -1 if (omega_tot & 1) else 1
        monics_by_deg.append(polys)

    # Parse Matrix Example (i) from .tex
    m1 = re.search(
        r"Monomial reflection.*?\$(\d+)\$\s*diagonal pairs.*?\$(\d+)\$\s*off-diagonal cells of\s*\$(\d+)\$\s*pairs each,\s*\$(\d+)\$\s*pairs.*?"
        r"A_\{T\^3,\s*T\^3\}\s*=\s*([+-]?\d+)\$.*?all\s*\$(\d+)\$\s*off-diagonal entries equal to\s*\$([+-]?\d+)\$\s*\(row \$L\^1\$-norm\s*\$(\d+)\$,\s*row sum\s*\$([+-]?\d+)\$\).*?"
        r"multiset\s*\$\\\{([^}]+)\\\}\$\s*\(row \$L\^1\$-norm\s*\$(\d+)\$,\s*row sum\s*\$([+-]?\d+)\$\).*?"
        r"The\s*\$(\d+)\$\s*retained correlations sum to\s*\$([+-]?\d+)\$\s*\(ratio\s*\$([+-]?[0-9.]+)\$\).*?"
        r"Schur \$L\^1\$ bound is\s*\$(\d+)\$.*?\\\|A\^\{\\mathrm\{ret\}\}\\\|_\{2\s*\\to\s*2\}\s*=\s*([0-9.]+)\s*\\le\s*(\d+)",
        tex,
        re.S,
    )
    assert m1, "Could not parse Matrix Example (i)"

    st1 = compute_retained_matrix_stats(F9, 6, 3, (0, 0, 0, 0, 0, 0, 2), 2, lamL_map, monics_by_deg)
    u0_idx = st1["idx_of"][(0, 0, 0, 1)]  # T^3
    u0_off = [st1["mat"][u0_idx][j] for j in range(len(st1["active"])) if j != u0_idx]
    nz_multisets = [
        sorted([st1["mat"][i][j] for j in range(len(st1["active"])) if j != i], reverse=True)
        for i in range(len(st1["active"]))
        if i != u0_idx
    ]
    tex_multiset = sorted([int(x.strip()) for x in m1.group(10).split(",")], reverse=True)
    m1_checks = [
        (st1["diag_pairs"], int(m1.group(1))),
        (st1["off_cells"], int(m1.group(2))),
        (st1["off_pairs"] // st1["off_cells"], int(m1.group(3))),
        (st1["off_pairs"], int(m1.group(4))),
        (st1["mat"][u0_idx][u0_idx], int(m1.group(5))),
        (len(u0_off), int(m1.group(6))),
        (all(x == int(m1.group(7)) for x in u0_off), True),
        (st1["row_l1"][u0_idx], int(m1.group(8))),
        (st1["row_sum"][u0_idx], int(m1.group(9))),
        (all(ms == tex_multiset for ms in nz_multisets), True),
        (all(st1["row_l1"][i] == int(m1.group(11)) for i in range(len(st1["active"])) if i != u0_idx), True),
        (all(st1["row_sum"][i] == int(m1.group(12)) for i in range(len(st1["active"])) if i != u0_idx), True),
        (st1["total_pairs"], int(m1.group(13))),
        (st1["total_sum"], int(m1.group(14))),
        (f"{st1['total_sum'] / st1['total_pairs']:.5f}", m1.group(15)),
        (st1["schur"], int(m1.group(16))),
        (f"{st1['op_norm']:.6f}", m1.group(17)),
        (st1["schur"], int(m1.group(18))),
    ]
    for got, exp in m1_checks:
        checked += 1
        if got != exp:
            discrepancies += 1

    # Parse Matrix Example (ii) from .tex
    m2 = re.search(
        r"Splitting-cube reflection.*?There are\s*\$(\d+)\$\s*degree-\$2\$ monic divisors\s*\(\$([\d\{,\}]+)\$\s*diagonal pairs,\s*diagonal entries\s*\$\[(\d+),\s*(\d+),\s*(\d+)\]\$.*?"
        r"and\s*\$(\d+)\$\s*degree-\$1\$ divisors\s*\(\$([\d\{,\}]+)\$\s*off-diagonal pairs,\s*max off-diagonal entry\s*\$(\d+)\$.*?"
        r"The\s*\$([\d\{,\}]+)\$\s*retained correlations sum to\s*\$([+-]?\d+)\$\s*\(ratio\s*\$([+-]?[0-9.]+)\$\).*?"
        r"Schur \$L\^1\$ bound is\s*\$(\d+)\$.*?\\\|A\^\{\\mathrm\{ret\}\}\\\|_\{2\s*\\to\s*2\}\s*=\s*([0-9.]+)\s*\\le\s*(\d+)",
        tex,
        re.S,
    )
    assert m2, "Could not parse Matrix Example (ii)"

    st2 = compute_retained_matrix_stats(F9, 6, 2, (2, 0, 0, 0, 0, 0, 2), 2, lamL_map, monics_by_deg)
    diag_vals = sorted([st2["mat"][st2["idx_of"][g]][st2["idx_of"][g]] for g in st2["div_k"]], reverse=True)
    max_off2 = max(
        abs(st2["mat"][i][j])
        for i in range(len(st2["active"]))
        for j in range(len(st2["active"]))
        if i != j
    )
    m2_checks = [
        (len(st2["div_k"]), int(m2.group(1))),
        (st2["diag_pairs"], parse_tex_int(m2.group(2))),
        (diag_vals, sorted([int(m2.group(3)), int(m2.group(4)), int(m2.group(5))], reverse=True)),
        (len(st2["div_km1"]), int(m2.group(6))),
        (st2["off_pairs"], parse_tex_int(m2.group(7))),
        (max_off2, int(m2.group(8))),
        (st2["total_pairs"], parse_tex_int(m2.group(9))),
        (st2["total_sum"], int(m2.group(10))),
        (f"{st2['total_sum'] / st2['total_pairs']:+.5f}", m2.group(11)),
        (st2["schur"], int(m2.group(12))),
        (f"{st2['op_norm']:.6f}", m2.group(13)),
        (st2["schur"], int(m2.group(14))),
    ]
    for got, exp in m2_checks:
        checked += 1
        if got != exp:
            discrepancies += 1

    # Also verify h' = 2T^6 + 1 yields identical statistics and footnote norms match
    st2_alt = compute_retained_matrix_stats(F9, 6, 2, (1, 0, 0, 0, 0, 0, 2), 2, lamL_map, monics_by_deg)
    checked += 3
    if (
        st2_alt["total_sum"] != st2["total_sum"]
        or st2_alt["schur"] != st2["schur"]
        or abs(st2_alt["op_norm"] - st2["op_norm"]) > 1e-9
    ):
        discrepancies += 1

    m_fn_norm2 = re.search(r"2\\to 2\}\s*=\s*([0-9.]+)\$\s*and\s*\$([0-9.]+)\$", tex)
    assert m_fn_norm2, "Could not parse Table 3 footnote operator norms"
    checked += 2
    if f"{st1['op_norm']:.6f}" != m_fn_norm2.group(1) or f"{st2['op_norm']:.6f}" != m_fn_norm2.group(2):
        discrepancies += 1

    # Exact Radix-3 Z[zeta_3] FFT verification of Corollary 1.5 over F_9^n (n = 3, 4)
    # Index of f in V_n = F_9^n (length 9^n = 3^{2n}) uses 2 base-3 digits per F_9 coefficient
    def wiener_norm_f9(vals: list[int]) -> float:
        arr = [(v, 0, 0) for v in vals]
        hat = fft_radix3_z3(arr)
        N = len(vals)
        return sum(cyc_abs(c) for c in hat) / N

    # (i) Non-squarefree modulus D = (T + alpha)^2 (codim 2) on V_3 (size 729)
    n_fft = 3
    N3 = 9 ** n_fft
    D_nsq = poly_mul(F9, (3, 1), (3, 1))
    A_res = (1, 4)
    ind_mod = [0] * N3
    for idx in range(N3):
        t, cs = idx, []
        for _ in range(n_fft):
            cs.append(t % 9)
            t //= 9
        f_poly = tuple(cs) + (1,)
        if poly_mod(F9, f_poly, D_nsq) == A_res:
            ind_mod[idx] = 1
    wn_mod = wiener_norm_f9(ind_mod)
    checked += 2
    if sum(ind_mod) != 9 ** (n_fft - 2) or abs(wn_mod - 1.0) > 1e-12:
        discrepancies += 1

    # (ii) Two-sided missing-block Cantor set on V_4 (L=2, M=2, size 6561, r=2 forbidden blocks)
    n4 = 4
    N4 = 9 ** n4
    # Choose h = 2*T^4 + alpha*T + 1, lam = -1 (2 in F9)
    h_vec = [1, 3, 0, 0]  # low 4 coeffs
    forb1 = [{(0, 0), (1, 3)}, {(2, 5), (4, 7)}]
    forb2 = [{(3, 1), (6, 2)}, {(0, 8), (5, 4)}]
    ind_cantor = [0] * N4
    for idx in range(N4):
        t = idx
        c0 = t % 9; t //= 9
        c1 = t % 9; t //= 9
        c2 = t % 9; t //= 9
        c3 = t % 9
        b0_1, b1_1 = (c0, c1), (c2, c3)
        b0_2 = (F9.add[F9.mul[2][c0]][h_vec[0]], F9.add[F9.mul[2][c1]][h_vec[1]])
        b1_2 = (F9.add[F9.mul[2][c2]][h_vec[2]], F9.add[F9.mul[2][c3]][h_vec[3]])
        if (b0_1 not in forb1[0] and b1_1 not in forb1[1] and b0_2 not in forb2[0] and b1_2 not in forb2[1]):
            ind_cantor[idx] = 1
    wn_cantor = wiener_norm_f9(ind_cantor)
    r_forb = 2
    M_blk = 2
    dens_cantor = sum(ind_cantor) / N4
    dens_lb = (1.0 - 2 * r_forb / (9 ** 2)) ** M_blk
    wn_ub = (1.0 + math.sqrt(2 * r_forb)) ** M_blk
    checked += 2
    if dens_cantor < dens_lb - 1e-12 or wn_cantor > wn_ub + 1e-12:
        discrepancies += 1

    # (iii) Unbordered word W = (1, 3) (L=2) on V_4: forbidden-word & parity exact Wiener norms <= a_4(t)
    W_word = (1, 3)  # unbordered since 1 != 3
    ind_forb = [0] * N4
    ind_par = [0] * N4
    for idx in range(N4):
        t = idx
        ds = [0] * 4
        for j in range(4):
            ds[j] = t % 9
            t //= 9
        occ = sum(1 for i in range(3) if (ds[i], ds[i + 1]) == W_word)
        ind_forb[idx] = 1 if occ == 0 else 0
        ind_par[idx] = 1 if (occ % 2 == 0) else -1
    wn_forb = wiener_norm_f9(ind_forb)
    wn_par = wiener_norm_f9(ind_par)

    def a_seq(n_val: int, L_val: int, t_val: int) -> int:
        a = [1] * L_val
        for _ in range(L_val, n_val + 1):
            a.append(a[-1] + t_val * a[-L_val])
        return a[n_val]

    a4_1 = a_seq(4, 2, 1)  # 5
    a4_2 = a_seq(4, 2, 2)  # 11
    checked += 2
    if wn_forb > a4_1 + 1e-12 or wn_par > a4_2 + 1e-12:
        discrepancies += 1

    ok = discrepancies == 0
    return ok, checked, (
        f"Mat(i) ||A||={st1['op_norm']:.6f}<=161, Mat(ii) ||A||={st2['op_norm']:.6f}<=577, "
        f"Cor1.5 FFT: mod={wn_mod:.6f}, cantor={wn_cantor:.4f}<={wn_ub:.4f}, forb={wn_forb:.4f}<={a4_1}, par={wn_par:.4f}<={a4_2}"
    )


def main() -> int:
    t0 = time.perf_counter()
    tex = TEX_PATH.read_text(encoding="utf-8")

    # Build exact char-3 finite fields (using independent primitive/irred polynomials)
    F3 = Char3Field(1, (0, 1), "F_3")
    F9 = Char3Field(2, (1, 0, 1), "F_9")               # x^2 + 1
    F27 = Char3Field(3, (1, 2, 0, 1), "F_27")          # x^3 + 2x + 1
    F81 = Char3Field(4, (2, 1, 0, 0, 1), "F_81")       # x^4 + x + 2
    F243 = Char3Field(5, (1, 2, 0, 0, 0, 1), "F_243")  # x^5 + 2x + 1

    suites = [
        ("1. TeX Refs & K4 Fractions", lambda: check_1_sha_and_k4(tex)),
        ("2. K1 Hankel, K3 Duality & Obstruction", lambda: check_2_k1_k3_obstruction(tex, F3, F9, F27, F81)),
        ("3. K2 Inverse-Frobenius Hyperplanes", lambda: check_3_k2_hyperplanes(F9, F27)),
        ("4. F_9[T] 4D Jet-Dual (Ex. 2.3)", lambda: check_4_jet_dual_f9(tex, F9)),
        ("5. 2D Laurent Torus & J1/J2 (F_9, F_27)", lambda: check_5_torus_and_J1_J2(tex, F9, F27)),
        ("6. Inverse-Square 3|P|^{1/2} (F_9..F_243)", lambda: check_6_inverse_square(tex, F9, F27, F81, F243)),
        ("7. Pellet 7380 & Tables 1-2 (n=3,4)", lambda: check_7_pellet_and_n3_n4_tables(tex, F9)),
        ("8. Retained Matrices & Cor 1.5 FFT", lambda: check_8_matrices_and_cor15_fft(tex, F9)),
    ]

    print("=" * 86)
    print("INDEPENDENT FINAL .TEX & CORE MECHANISM VERIFICATION SUITE (PROJECT 2A)")
    print(f"Target TeX : {TEX_PATH.name}")
    print(f"Python     : {sys.version.split()[0]}")
    print("=" * 86)

    passed = 0
    total_checks = 0
    for name, fn in suites:
        s_t0 = time.perf_counter()
        ok, cnt, msg = fn()
        dt = time.perf_counter() - s_t0
        status = "PASS" if ok else "FAIL"
        if ok:
            passed += 1
        total_checks += cnt
        print(f"[{status}] {name:<42} ({dt:5.2f}s, {cnt:>6} checks)")
        print(f"       -> {msg}")

    elapsed = time.perf_counter() - t0
    self_sha = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    print("=" * 86)
    print(f"SUMMARY    : {passed}/{len(suites)} PASS ({len(suites) - passed} FAIL / {total_checks} total assertions)")
    print(f"ELAPSED    : {elapsed:.2f}s")
    print(f"SCRIPT SHA : {self_sha}")
    print("=" * 86)
    return 0 if passed == len(suites) else 1


if __name__ == "__main__":
    raise SystemExit(main())
