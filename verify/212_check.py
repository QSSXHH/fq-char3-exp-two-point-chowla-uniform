"""Rational verification of the common constants in 212. No floating point."""
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
from math import isqrt
if not __debug__:
    raise RuntimeError("Run without -O")
b=run_path(str(Path(__file__).with_name("171_check.py")))
log,sawin=b["log"],b["sawin"]

def data(r,x,y):
    s,t=1+x,1+y
    xi,eta=x/s,y/t
    F,G=1+r*xi,1+r*eta
    A,B=s*F,t*G
    D=1-xi*eta*r*r
    delta=1-(xi+eta+xi*eta)*r*r-2*xi*eta*r**3
    H,C,T=A*B/(r*D),A/r,r*F*G/delta
    z=1/(C*H)
    R=x+y+x*y
    assert 0<r<1 and 0<D<1 and delta>0 and H>R and C>1 and T>1 and z<1
    S=1+z/(1-z)*(1+y)*(1+(1+x)*y/(H-R))*(1+eta*r*F/D+xi*r*G/D)
    S+=z*(1+y)*G/(D*(C*C-1))
    return C,T,H,S

def check():
    q=389
    u=Q(4211,10000)
    r,x,y=Q(546,1000),Q(632,100),Q(67,100)
    C,T,H,S=data(r,x,y)
    assert C*C>q and x*y>1 and y<1
    c,t,h,_=data(Q(1,2),Q(1),Q(1))
    low=Q(1,2)*log(q)-log(h)-Q(1,q)*(Q(1,2)*log(q)+log(t))
    high=Q(1,2)*log(q)+(1-u)*log(x*y)-log(H*S)-Q(1,q)*log(C*T)
    SW=sawin(q,u,u)
    print('low high Sawin',*(v.floor() for v in [low,high,SW]))
    print('C,T,H,S x 1e9',*(int(v*10**9) for v in [C,T,H,S]))
    assert min(v.a for v in [low,high,SW])>Q(8,10000)
    def prime(p):
        return p>=2 and all(p%j for j in range(2,isqrt(p)+1))
    new=[j for j in range(389,449) if prime(j)]
    other=[]
    for p in range(5,389):
        if not prime(p):continue
        v=p
        while v<449:
            other.append(v)
            v*=p
    assert [z for z in sorted(other) if not prime(z)]==[25,49,121,125,169,289,343,361]
    print('new',new,'remaining',len(other))
    assert len(new)+len(other)==92
if __name__=='__main__':
    check()
