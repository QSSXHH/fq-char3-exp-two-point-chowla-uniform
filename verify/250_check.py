"""250: rational interval audit of the generic anchor argument. No geometric claims."""
from fractions import Fraction as Q
if not __debug__:
    raise RuntimeError("Do not use -O")


def unit_log_bounds(a):
    assert 1 <= a <= 2
    z = (a-1)/(a+1)
    lo = 2*sum(z**(2*i+1)/(2*i+1) for i in range(34))
    return lo, lo+2*z**69/(69*(1-z*z))


def logs(terms):
    lo, hi = Q(0), Q(0)
    for c,a in terms:
        b = Q(a)
        assert b > 0
        t = 0
        while b < 1:
            b *= 2
            t -= 1
        while b >= 2:
            b /= 2
            t += 1
        for factor, arg in [(Q(c), b), (Q(c)*t,Q(2))]:
            l,r = unit_log_bounds(arg)
            lo += min(l*factor,r*factor)
            hi += max(l*factor,r*factor)
    assert hi-lo < Q(1,10**28)
    assert int(lo*10**9//1)==int(hi*10**9//1)
    return int(lo*10**9//1)


def entropy(a,b):
    assert 0 < b < a
    return [(-a,a),(b,b),(a-b,a-b)]


def inputs(r,x,y):
    r,x,y=map(Q,(r,x,y))
    xi,eta=x/(1+x),y/(1+y)
    F,G=1+r*xi,1+r*eta
    A,B=(1+x)*F,(1+y)*G
    D=1-r*r*xi*eta
    H,C=A*B/(r*D),A/r
    Delta=1-(xi+eta+xi*eta)*r*r-2*xi*eta*r**3
    Xi=G/D
    assert 0<r<1 and Delta>0 and 0<D<1 and C>1
    assert C==H*D/B
    assert 0<y<1<x*y and 1<x*Xi<C*D
    return H,C,D,x*Xi,x*y


def high(q,p,u,z,I):
    H,C,D,W,xy=I
    return logs([((1-z)/2,q),(-(1-z)/(p-1),W),(1-u,xy),(-1,H),(z,C/D)])


def sawin(q,u):
    return logs([(u/2,q)]+entropy(1-u,u)+entropy(2-u,u))


def low(q,p):
    r=Q(1,2)
    F=G=1+r/2
    Delta=1-Q(5,4)*r*r-Q(1,2)*r**3
    H=4*F*G/(r*(1-r*r/4))
    T=r*F*G/Delta
    assert H==Q(40,3) and T==Q(5,4)
    return logs([(Q(p-1,2*p),q),(-1,H),(-Q(1,p),T)])


def check():
    q=p=331
    u=Q(".42833")
    assert u+Q(1,p)<Q(".44")
    I=inputs(".6453","5.502",".6352")
    a,b=sawin(q,u),low(q,p)
    ends=[high(q,p,u,Q(z),I) for z in ("0",".364",".392",".44")]
    print("Sawin, low, high at z=0, .364, .392, .44:",a,b,*ends)
    assert min(a,b,*ends)>0
    assert min(ends)>840000
    count=0
    for p in (3,5,7,19,331):
        for n in (7,32,113,331,666):
            for j in range(5+n//p, 1+n//2):
                for T in range(1,n-j+2):
                    m=n-T+1
                    e=(p*(j-4-(m-1)//p)+1)//(p-1)
                    j1=j-1-e
                    assert 0<=e<=m-4 and j1==3+(m-1)//p-(1+e)//p
                    assert 3<=j1<=n-T-e
                    assert (j1-6)*(p-1)<=n-T-j
                    r0=j1-1
                    for rho in (0,n-T-e-r0-1):
                        fixed=T+e+r0+rho
                        assert T+j-2+rho==fixed<=n-1
                        assert n-fixed>=j-T-rho
                    count+=1
    print("Discrete samples of (p,n,j,T):",count)
if __name__=="__main__":
    check()
