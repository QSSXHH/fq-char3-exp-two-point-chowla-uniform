"""Rational certificates for 182i. Only finite algebra and inequalities."""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Use Python without -O")
f = run_path(str(Path(__file__).with_name("171_check.py")))
ln, sawin = f["log"], f["sawin"]
# q, cutoff u0 in millionths, r, y, delta in ten-thousandths.
table = [
    (353,425386,5459,6286,147),
    (359,424614,5346,6316,671),
    (367,423603,5204,6357,1389),
    (373,422858,5102,6387,1942),
    (379,422123,5006,6417,2508),
    (383,421639,4944,6436,2891),
    (389,420922,4854,6465,3476),
    (397,419980,4741,6503,4275),
    (401,419516,4687,6522,4682),
    (409,418600,4584,6559,5510),
    (419,417478,4462,6603,6574),
    (421,417257,4439,6612,6790),
    (431,416163,4326,6656,7888),
    (433,415947,4305,6664,8111),
    (439,415305,4242,6689,8788),
    (443,414881,4201,6706,9244),
    (449,414252,4142,6731,9937),
    (529,406531,3897,7414,7698)]
# q, p, u, v, r, y. If y>1 then 0<=b/n<=v, if y<1 then b/n>=v.
small = [
    (25,5,".71",".99",".6495",".0033"),
    (49,7,".34",".90",".6629",".038"),
    (125,5,".239","0",".2207","100000"),
    (125,5,".347",".85",".5386",".071"),
    (343,7,".191","0",".3512","1"),
    (343,7,".617","0",".1388","100000"),
    (625,5,".244","0",".3045","1"),
    (343,7,".334",".1",".2395","5.752"),
    (625,5,".402",".1",".2000","6.154")]


def check(q,p,u,v,r,y,delta=Q(1)):
    w = y/(1+y)
    A, C, R, den = (1+r)/r, 1+w*r, 1-w*r*r, 1-r-2*w*r*r
    assert y>0 and r>0 and den>0 and 0<w<1 and R>0
    T = r*C/den
    assert q*T*T>1
    s = Q(1,2)*ln(q)
    base = s-ln(A)-Q(1,p)*(s+ln(T))
    g = ((1-u)*base-v*ln(1+y)-(1-v)*ln(1+1/y)
         -(1+u)*ln(C)+(u+delta)*ln(R))
    assert base.a > 0 and g.a > 0
    return g


def verify():
    primes = [q for q in range(353,457)
              if all(q%j for j in range(2,isqrt(q)+1))]
    assert [t[0] for t in table] == primes+[529]
    assert 23**2==529
    print("q u*10^6 r*10^4 y*10^4 delta*10^4 G*10^9 F*10^9")
    for q,i,j,k,m in table:
        p = 23 if q==529 else q
        u = Q(i,10**6)
        r,y,d = (Q(x,10**4) for x in (j,k,m))
        assert Q(".40")<u<Q(".43") and y<1 and 0<d<1
        g = check(q,p,u,u,r,y,d)
        # Diagonal slope is constant. Compare the intercept at u=v=0.
        assert check(q,p,Q(0),Q(0),r,y,d).a>g.b
        a = sawin(q,u,u)
        assert min(g.a,a.a)>Q(1,10**8)
        print(q,i,j,k,m,g.floor(),a.floor())
    print("q p u v r y G*10^9")
    for q,p,*row in small:
        assert q in [p**e for e in (2,3,4)]
        g = check(q,p,*map(Q,row))
        assert g.a>Q(".00017")
        print(q,p,*row,g.floor())
    for p in (5,7):
        r = Q(p-1,p+1)
        bound = (Q(p-1,2*p)*ln(p)-ln((1+r)/r)-Q(1,p)*ln(r/(1-r)))
        assert bound.b < Q("-.411" if p==5 else "-.170")
        print("obstruction",p,bound.floor())


def bridges():
    for q,p,u,v,r,y in [
        (449,449,".41395",".41433",".414",".673"),
        (529,23,".39901",".40815",".37885",".73152"),
    ]:
        u,v,r,y = map(Q,(u,v,r,y))
        alpha = Q(1,p) if p==449 else Q(p+1,p*p+1)
        gap = u + alpha*(1-2*u) - v
        assert 0<gap and Q(".39")<u<v<Q(".42")
        assert 0<y<1 and 0<alpha<Q(1,2)
        a = sawin(q,u,v)
        g = check(q,p,u,v,r,y)
        assert a.a > Q(".00001") and g.a > Q(".00018")
        w = y/(1+y)
        R,C = 1-w*r*r,1+w*r
        T = r*C/(1-r-2*w*r*r)
        s = Q(1,2)*ln(q)
        loss = s-ln((1+r)/r)-Q(1,p)*(s+ln(T))+ln(C/R)
        slope = loss+(1-2*alpha)*ln(y)
        assert slope.a>1
        diag = (g+(v-u)*ln(y)).floor()
        if p==449:
            assert diag>50000
        print("bridge",q, "gap",gap, "Sawin, G, -slope, Gdiag",a.floor(),g.floor(),slope.floor(),diag)


if __name__=="__main__":
    verify()
    bridges()
