"""Exact arithmetic for note 209. Does not verify geometric theorems."""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Use python without -O")
f = run_path(str(Path(__file__).with_name("171_check.py")))
ln, sawin = f['log'], f['sawin']


def verify(q=457,p=457,u=Q(".414"),r=Q(".414"),y=Q(".675")):
    eta = Q(".00001")
    l = 1-u
    w = y/(1+y)
    v = 1-(1+2*w)*r**2-2*w*r**3
    A = (1+r)/r
    B = (1+w*r)/(1-w*r*r)
    T = r*(1+r)*(1+w*r)/v
    assert 0<y<1 and 0<r<1 and v>0 and 0<w<1
    assert (1+r)**4*B**2 < q and T**2*q > 1 and q>5
    assert Q(".331") < u < Q(".48") and 3*u>1
    s = Q(1,2)*ln(q)
    slope = s + ln(B*y/A) - Q(1,p)*(s+ln(T))
    margin = l*slope - ln((1+y)*B**2) - eta*ln(5) - (eta/p)*(s+ln(T))
    assert l > (l+eta)/p
    a = sawin(q,u,u)
    print(q, "slope, mixed, Sawin (floor x1e9)",[i.floor() for i in [slope,margin,a]])
    assert min(slope.a, margin.a, a.a)>0
    return margin, a


def masks():
    # Single-prime coefficient identities independently checked on degrees 1..6.
    def shift(f,d):return {k+d:v for k,v in f.items() if v}
    def diff(f,g):return {k:f.get(k,0)-g.get(k,0) for k in f.keys()|g.keys()
                           if f.get(k,0)!=g.get(k,0)}
    def gamma(d,m):
        return {0:1} if m==0 else {m*d:1,(m-1)*d:-1}
    def mob(m):return 1 if m==0 else -1 if m==1 else 0
    for d in range(1,7):
        for m in range(10):
            g = gamma(d,m)
            assert mob(m+1)==-mob(m)*(m==0)
            assert gamma(d,m+1)==diff(shift(g,d),g if m==0 else {})


def domains():
    primes = [p for p in range(5,701) if all(p%k for k in range(2,isqrt(p)+1))]
    old = sorted({p**a for p in primes for a in range(1,6)
                  if p**a<701 and p**a!=625})
    gain = [p for p in primes if p>=457]
    left = [q for q in old if q not in gain]
    extra = [q for q in left if q not in primes]
    assert len(old)==132 and len(gain)==38 and len(left)==94
    assert extra == [25,49,121,125,169,289,343,361,529]
    print("new:",gain)
    print("remaining:",len(left),len(left)-len(extra),"prime fields and",extra)


if __name__=="__main__":
    verify()
    masks()
    domains()

