"""Check 254H endpoints and the p-th-power degree obstruction. No cycles tested."""
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Assertions required")
base = run_path(str(Path(__file__).with_name("190ar_check.py")))
model, log, sawin = (base[k] for k in ("model", "log", "sawin"))
p, q, u, cap = 19, 19**2, Q(".41723"), Q(".45")
alpha = Q(p+1, p**2+1)
v = u + alpha*(1-2*u)
assert u + (1-u)/p < cap < Q(1, 2)
assert u + Q(1, p) < Q(1, 2)
sigma = Q(1, 2)*log(q)
small = (1-Q(1, p))*sigma - log(Q(40, 3))-Q(1, p)*log(Q(5, 4))


def saving(pars, z, tau, delta, paired):
    r, x, y = map(Q, pars)
    H, C, D, Xi, _ = model(r, x, y)
    W = x*Xi
    assert 0 < y < 1 < x*y and 1 < W < C*D
    if paired:
        assert 1 < Xi < 4
        assert x*x*Xi*(Xi-1) < 16
        assert W**4 < 48*(C*D)**2
        assert W**3 < 4*(C*D)**2
        W = 4
    return ((1-z)*sigma+(1-u)*log(x)+(1-v)*log(y)-log(H)
            + z*log(C/D)-tau*log(W)-delta*log(D))


if __name__ == "__main__":
    pars = (".61215", "5.239", ".63968")
    other = (".66", "7", ".66")
    cases = {"Sawin": sawin(q, u, v), "low": small}
    for z in (Q(0), cap):
        t = (1-z)/(p-1)
        cases[f"paired z={z}"] = saving(pars, z, t, 0, True)
        cases[f"saturated z={z}"] = saving(other, z, t, 1-2*z, False)
        cases[f"R <= 2n/5 z={z}"] = saving(pars, z, t, Q(3,5)-z, False)
        for a in (Q(0), t):
            delta = (153*a-z)/19
            cases[f"derivative zero z={z} tau={a}"] = saving(pars, z, a, delta, False)
    for k, val in cases.items():
        print(k, val.floor())
        assert val.a > 0
    print("Endpoint checks passed. The paired estimate is conditional.")

