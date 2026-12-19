"""Finite rational certificate for 213. Uses the interval log of 171."""
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
from math import isqrt
if not __debug__:
    raise RuntimeError("Do not use -O")
base=run_path(str(Path(__file__).with_name("171_check.py")))
log,sawin=base["log"],base["sawin"]

def check():
    q=337
    u=Q(42756,100000)
    r,x,y=Q(631,1000),Q(5446,1000),Q(645,1000)
    S=Q(100412,100000)
    s,t=1+x,1+y
    xi,eta=x/s,y/t
    F,G=1+xi*r,1+eta*r
    A,B=s*F,t*G
    D=1-xi*eta*r*r
    delta=1-(xi+eta+xi*eta)*r*r-2*xi*eta*r**3
    H,C,T=A*B/(r*D),A/r,r*F*G/delta
    assert 0<r<1 and 0<y<1<x*y and delta>0 and 0<D<1 and C>1 and T>1
    assert u+Q(1,q)<Q(44,100)
    z=1/(C*H)
    U=x+y+x*y
    a,b=z/D,U/(H*D)
    X,Y=xi*r*G/D,eta*r*F/D
    Z=G/(D*(C*C-1))
    assert 0<a<b<1
    eq=t*a/(1-a)*(1+s*y/(H*D-U))
    tail=eq+t*D*(a**3*(Y+Z)+a*s*y/(H*D)*b*(Y+X)/(1-a/b))
    e1=z*t*(1+Y+Z)
    e2=a*t*(1+s*y/H*(1+X+Y)+z*(1+Y+Z))
    print("simple double tail",*(int(v*10**9) for v in [e1,e2,tail]))
    assert 1+max(e1,e2,tail)<S
    # Enumerate the first 30 values from the terminal states of 198z.
    for e in range(1,31):
        se=0
        for i in range(1,e+1):
            for k in range(i,e+1):
                P=t if i==k else s*t*y*U**(k-i-1)
                se+=z**i*P/H**(k-i)/D**(k-int(k==e))*(1+(k==e)*(Y+(i<k)*X))
        se+=t*z**e*Z/D**(e-1)
        assert se<=(e1 if e==1 else e2 if e==2 else tail)
    lam=D**2
    zp=z/lam**2
    assert U<H*lam and lam*C>1 and zp<1
    assert lam>(1-lam)*max(xi,eta)*r
    Xp=xi*r*G/D/(lam-(1-lam)*xi*r)
    Yp=eta*r*F/D/(lam-(1-lam)*eta*r)
    Zp=G/(D*((lam*C)**2-1))
    Sp=1+zp*t/(1-zp)*(1+Yp+s*y/(H*lam-U)*(1+Xp+Yp))+zp*t*Zp
    print("large x 1e9",int(Sp*10**9))
    assert Sp>S and D*Sp**10<S**10
    # middle degrees, Sawin and merged dimension estimate
    assert Q(2,1)*Q(5,4)**2/Q(15,16)==Q(10,3)
    h0=Q(40,3)
    t0=Q(1,2)*Q(5,4)**2/(1-Q(5,4)*Q(1,4)-Q(1,2)*Q(1,8))
    low=Q(1,2)*log(q)-log(h0)-Q(1,q)*(Q(1,2)*log(q)+log(t0))
    slope=log(C*S/D)+Q(1,q-1)*log(C*T)-Q(1,2)*log(q)
    saving=Q(1,2)*log(q)+(1-u)*log(x*y)-log(H*S)-Q(1,q-1)*log(C*T)
    sw=sawin(q,u,u)
    print("C,T,H,D x 1e9",*(int(v*10**9) for v in [C,T,H,D]))
    print("low slope high Sawin",*(v.floor() for v in [low,slope,saving,sw]))
    assert min(v.a for v in [low,slope,saving,sw])>Q(1,10000)
    def prime(p):
        return p>=2 and all(p%i for i in range(2,isqrt(p)+1))
    added=[j for j in range(337,389) if prime(j)]
    other=[]
    for p in range(5,337):
        if not prime(p):continue
        v=p
        while v<389:
            other.append(v)
            v*=p
    print("added",added,"remaining",len(other))
    print("non-primes", [j for j in sorted(other) if not prime(j)])
    assert len(added)+len(other)==82
if __name__=="__main__":
    check()
