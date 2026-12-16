"""Finite checks of Section 12. These cannot establish asymptotic cancellation."""
from pathlib import Path
from math import comb, prod
from fractions import Fraction
import re

def check(cond, context):
    if not cond:
        raise ValueError(context)

def check_text():
    paper_dir = Path(__file__).resolve().parent.parent / "paper"
    for fname in ("main.tex", "main_zh.tex"):
        tex = (paper_dir / fname).read_text(encoding="utf-8-sig")
        labels = re.findall(r"\\label\{([^}]+)\}", tex)
        refs = re.findall(r"\\(?:eq)?ref\{([^}]+)\}", tex)
        check(len(set(labels)) == len(labels), f"duplicate labels in {fname}")
        check(set(refs) <= set(labels), f"missing labels in {fname}: {sorted(set(refs) - set(labels))}")
        check("\ufffd" not in tex, f"encoding issue in {fname}")
        print(f"Document {fname}: {len(labels)} labels, {len(refs)} refs (0 duplicate, 0 missing)")

def sieve():
    # Squarefree formal primes, 1 bit per prime. All calculations use integers.
    cases = weights = tot = 0
    for q in [3,9,27]:
        ds = [1,1,2,2,3,4,5]
        masks = range(1<<len(ds))
        factors = [[d for i,d in enumerate(ds) if a>>i & 1] for a in masks]
        norm = [q**sum(t) for t in factors]
        phi = [prod(q**d-1 for d in t) for t in factors]
        Z = phi[-1]
        for j in range(1,33):
            E = [a for a in masks if sum(factors[a])<=j and max(factors[a],default=0)<=j//4]
            g = sum(Z//phi[a] for a in E)  # Z G_*
            xi = {a: (-1)**a.bit_count()*norm[a]*sum(Z//phi[r] for r in E if r&a==a)
                  for a in E}  # g xi_a
            check(xi[0]==g and max(map(abs,xi.values()))<=g,(q,j,"weights"))
            gamma = [0]*len(masks)
            for a,xa in xi.items():
                for b,xb in xi.items():
                    gamma[a|b]+=xa*xb
            check(sum(v*(norm[-1]//norm[e]) for e,v in enumerate(gamma))==Z*g*norm[-1],(q,j,"second moment"))
            for a in masks:
                check(sum(abs(v) for e,v in enumerate(gamma) if a&e==e)<=g*g*4**a.bit_count(),(q,j,a))
            cases+=1
            weights+=len(E)
            tot+=len(masks)
    for e in range(200):
        check(comb(e+7,7)**2<=comb(e+63,63), ("tau8",e))
        check(comb(e+65,63)<=comb(65,2)*comb(e+63,63), ("tau64",e))
    print("Selberg: cases",cases,"weights",weights,"absolute divisor sums",tot,"local moment tests",400)

def transfer():
    cases = 0
    for den in [4,11,97,7919]:
        for s in [1,2,19,8000,10**7]:
            # eta0 = min(1/(a+1), 1/(2(den+1)+s)), with alpha=1/a.
            for a in [43,100,10000]:
                r = max(a+1,2*(den+1)+s)
                for j in [0,1,2,3,99,10000]:
                    for t in [0,1,r//2,r-1]:
                        ell = j*r+t
                        if ell==0: continue
                        check(a*j<=ell-j and 2*(den+1)*j<=max(0,ell-s),(den,s,a,ell))
                        cases+=1
    print("Schur cutoff:",cases,"boundary tests")
    for n in [2,3,7,30,100]:
        q = 3
        while q<=4*n*(n-1): q*=3
        odd = (q**n-2*(q-2)**n+(q-4)**n)//4
        density = Fraction(odd,q**n)
        check(Fraction(1,q*q)<=density<=Fraction(n*(n-1),q*q)<Fraction(1,4*q),(n,q))
    print("Parity support: 5 exact examples between q^(-2) and 1/(4q) (strict upper bound)")

if __name__ == "__main__":
    check_text()
    sieve()
    transfer()
    print("PASS. Only finite identities, inequalities and document structure tested.")
