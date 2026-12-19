"""Independent checks of the margins, membership and counts for AG22.
Decimal ln is correctly rounded. This is a separate high-precision check.
Use ag22_pincer_check.py for outward rational intervals.
"""
from decimal import Decimal as D, getcontext
from math import isqrt
if not __debug__:
    raise RuntimeError("Assertions required")
getcontext().prec = 56


def H(x, y):
    return x*x.ln() - y*y.ln() - (x-y)*(x-y).ln()


def geom(q, p, b, f, t, v):
    b, f, t, v = map(D, (b,f,t,v))
    s = D(q).ln()/2
    assert f <= 1-1/D(p)
    z = f*b/(2*(1+b-f*b))
    assert q*z*z > 1
    w, m = D(9)/7, D(33)
    assert m*w*w<q and w*w < m
    k = (1+2*t+2*t/v)/(1-2*t-2*t*v)
    assert 0<t<v*k<1 and 2*t*(1+v)<1 and k>1
    pairs = [((1+2*z).ln(),f*(s+z.ln())-(1+2*z).ln()),
             ((1+1/m).ln()+(1+1/(m*w)).ln()/2,
              (1+1/m).ln()+(s-m.ln()/2-w.ln())/2)]
    denom = (1+t)**2*k**3*(v*k)**2
    for a, c in [(D('.5'),D('.5')),(f,D('.5')),(f,f)]:
        pairs.append((k.ln()+(1+t*t/denom).ln()/2,
                      a*s-(a+c-1)*((1+t)/t).ln()-k.ln()-(2*c-1)*(v*k).ln()))
    assert all(0<B<s-D(3).ln() for C,B in pairs)
    return [b*B-C for C,B in pairs]


def sawin(q,u,v):
    return v*D(q).ln()/2 - H(1-v,u) - H(2-v,v)


def audit():
    fields = {}
    for p in range(5,1277,2):
        if not any(p%d == 0 for d in range(2,isqrt(p)+1)):
            q = p
            while q < 1277:
                assert q not in fields
                fields[q] = p
                q *= p
    assert len(fields)==215
    z = D('0.37498')
    a = D(997)/3000
    costs = [z*D(1091).ln()/2 - (1-z)*D(2).ln()-H(2-z,z),
             a*D(151).ln()/2 - H(2-a,a),
             sawin(625,D(3)/8,D(45)/104)]
    assert min(costs)>D('0.0004206')
    print("Z1a, Z1b, Z2 margins", [float(c) for c in costs])
    from fractions import Fraction as F
    import ag22_pincer_check as cert
    corners = [(841, '.379', '.3855'), (853, '.384', '.384')]
    for q,u,v in corners:
        assert sawin(q,D(u),D(v))>D('.00163')
        assert cert.F_S1(F(u),F(v),q).lo>F('.00163')
    assert cert.F_Lambda(F('.413'),625).lo > F('.01267')
    assert cert.F_Lambda(F('.37498'),1091).lo > F('.0004206')
    assert cert.F_Mu(F(997,3000),151).lo > 0
    assert 4*(F('.415')-F('.37498')) < 1-2*F('.415')
    assert 28*(F('.3855')-F('.379')) < 1-2*F('.3855')
    assert 4*F('.250005')<1+F(1,3) and F('.250005')+2*F('.37499')<1
    assert 3*F('.332')<1
    for q,u,v in corners:
        print('simplified corner',q,u,v, float(sawin(q,D(u),D(v))))
    old, joined, fails = [], [], []
    for q,p in sorted(fields.items()):
        if q >= 1091 or q==625:
            old.append(q)
            continue
        if q<841:
            fails.append(q)
            continue
        if q==841:
            assert p==29
            b,f,t,v = '.2355','.907','.00315','.0491'
        else:
            assert q>=853 and p>=31
            b,f,t,v = '.232','.908','.00308','.0487'
        beta=D(p+1)/(p*p+1)
        u=(1-D(b)-beta)/(2*(1-beta))
        y=1-D(b)-u
        assert D(3)/8<u<y and 5*y+2*u<3
        vals = geom(q,p,b,f,t,v) + [sawin(q,u,y)]
        assert min(vals)>D('0.00032')
        joined.append((q,min(vals)))
    powers=[q for q in fails if fields[q] != q]
    assert (len(old),len(joined),len(fails)) == (25,37,153)
    assert powers==[25,49,121,125,169,289,343,361,529]
    print("additional fields using geometry", len(joined))
    print("minimum tested geometric or Sawin margin", min(joined,key=lambda p:p[1]))
    print("remaining:",len(fails), "remaining prime fields", len(fails)-len(powers))
    print("remaining extension fields", powers)


if __name__=='__main__':
    audit()
