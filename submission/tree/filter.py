"""Rational certificate of the finite Gaussian filter polynomial."""
from fractions import Fraction as F
from math import factorial,comb
import json
from pathlib import Path


def rational_coefficients(data):
    h,n,N=(data[k] for k in ('h','n','N'))
    assert h>0 and h%2==0 and h*n>2*data["R"]+3
    tau=F(data["tau"])
    assert F(0)<tau<F(1,2)
    y=(1-tau**2)**(h//2)
    b=F(1,2**(h//2))
    c=[F(0)]*n+[F(x,10**10) for x in data['coefficients']]
    free=data['free']
    assert len(c)==N+1 and len(set(free))==len(free)==5
    assert all(n<=i<=N for i in free)
    for i in free: c[i]=0
    eqs=[]
    for u,order,rhs in [(y,0,0),(y,1,0),(1/y,0,-1),(1/y,1,0),(b,0,0)]:
        row=[u**j*j**order for j in range(N+1)]
        eqs.append(([row[i] for i in free],rhs-sum(v*z for v,z in zip(row,c))))
    M=[a+[rhs] for a,rhs in eqs]
    for i in range(5):
        p=M[i][i]
        assert p
        M[i]=[x/p for x in M[i]]
        for j in range(5):
            if j!=i:
                M[j]=[x-M[j][i]*q for q,x in zip(M[i],M[j])]
    for i,k in enumerate(free):c[k]=M[i][-1]
    for row,rhs in eqs:assert sum(x*c[i] for x,i in zip(row,free))==rhs
    return c


def power_to_bernstein(p):
    N=len(p)-1
    scaled=[x*factorial(i)*factorial(N-i) for i,x in enumerate(p)]
    return [sum(v*comb(j,i) for i,v in enumerate(scaled[:j+1])) for j in range(N+1)]


def positive(b,depth=0):
    if min(b)>0: return (1,depth)
    assert depth<25 and b[0]>0 and b[-1]>0
    left,right=[],[]
    while b:
        left.append(b[0]<<(len(b)-1))
        right.append(b[-1]<<(len(b)-1))
        b=[x+y for x,y in zip(b,b[1:])]
    a,da=positive(left,depth+1)
    m,dm=positive(right[::-1],depth+1)
    return a+m,max(da,dm)


def check(c):
    N=len(c)-1
    scale=10**12
    # Check a pointwise lower approximation on the unit circle.
    lower=[int(scale*x//1) for x in c]
    p=[scale-2*(N+1)]+[0]*N
    previous,current=[0]*(N+1),[1]+[0]*N
    for j,w in enumerate(lower):
        p=[a+2*w*b for a,b in zip(p,current)]
        if j==N:break
        # T_{j+1}(2u-1) from the preceding polynomials.
        factor=1 if j==0 else 2
        previous,current=current,[factor*(2*x-y)-z for x,y,z in
                                  zip([0]+current[:-1],current,previous)]
    leaves,depth=positive(power_to_bernstein(p))
    print("positive Bernstein intervals and maximum depth",leaves,depth)
    # In the even moments, verify a negative prefix then a positive tail.
    assert 1+2*sum(c)>0 and c[-1]>0
    first = None
    for m in range(1,65):
        moment=sum(x*j**(2*m) for j,x in enumerate(c))
        if moment > 0:
            if first is None: first=m
        else:
            assert first is None and moment < 0
        if c[-1]*N**(2*m) > sum(-x*j**(2*m) for j,x in enumerate(c) if x<0):
            assert first is not None and first>1
            print("first positive moment and dominance indices",first,m)
            break
    else:
        raise AssertionError("no dominant moment")
    print("real-axis coefficient checks passed")


def verify(data):
    c=rational_coefficients(data)
    K=data['h']*data['N']
    print("h n N R",*(data[k] for k in ("h","n","N","R")))
    print("degree of P and radius",K-2,K//2-1)
    check(c)
    print("Filter checks passed.")


if __name__=="__main__":
    import sys
    verify(json.loads(Path(sys.argv[1]).read_text()))
