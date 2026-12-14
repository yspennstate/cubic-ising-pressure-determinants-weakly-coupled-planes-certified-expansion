"""Run python C00-box.py 10 | python C00-cert.py. Exact rational enclosures."""
from fractions import Fraction as F
from math import comb
import sys
def interval(x,y,d=12):
    t=10**d
    def fixed(k):
        return f"{k//t}.{k%t:0{d}d}"
    return f"[{fixed(x*t//1)}, {fixed(-((-y*t)//1))}]"
def log_bounds(x,n=72):
    if x<1:
        a,b=log_bounds(1/x,n)
        return -b,-a
    z=(x-1)/(x+1)
    a=2*sum(z**(2*j+1)/(2*j+1) for j in range(n))
    return a,a+2*z**(2*n+1)/((2*n+1)*(1-z*z))
def chebyshev(c,m):
    # Q_m-B = integral of Σ_{a=1}^{2m} d_a u^{a-1}/(1+u^m)^2 from 0 to 1.
    coeff={m:F(1),2*m:F(1)}
    for j in range(1,m):
        coeff[j]=-c[j]
        coeff[2*m-j]=c[j]
    n=64
    s=F(0)
    for a,v in coeff.items():
        beta=F(1,a)
        for j in range(n):
            s+=v*beta*F(j+1,4*2**j)
            beta*=F(m*(j+1),a+m*(j+1))
    err=sum(abs(v)/a for a,v in coeff.items())*F(n+2,2**(n+1))
    return s-err,s+err
if __name__=='__main__':
    c=list(map(F,sys.stdin))
    assert c[0]==1 and len(c)>=8
    B0,B1=[F(3,2)*v for v in log_bounds(F(14,9))]
    for m in (8,11):
        if m>len(c):continue
        lo,hi=chebyshev(c,m)
        print("m",m,"Q",interval(B0+lo,B1+hi),"p",interval(B0+lo-F(1,m),B1+hi))

# Optimized signed residuals using only rational arithmetic.
from math import lcm
def solve(g):
    n=len(g)
    for j in range(n):
        g[j]=[q/g[j][j] for q in g[j]]
        for i in range(n):
            if i==j:continue
            g[i]=[p-g[i][j]*q for p,q in zip(g[i],g[j])]
    return [row[n] for row in g]
def convolve(a,b):
    d=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            d[i+j]+=x*y
    return d
def construct(c,n,upper):
    A=[F(comb(2*j,j)+2*sum(comb(2*j,j-k)*c[k] for k in range(1,j+1)),4**j)
         for j in range(2*n+1)]
    f=[F(1),F(-1)] if upper else [F(0),F(1)]
    w=[f[0]*A[i]+f[1]*A[i+1] for i in range(2*n)]
    p=solve([w[i:i+n]+[-w[i+n]] for i in range(n)])+[F(1)]
    d=convolve(f,convolve(p,p))
    b=[F(0)]+[sum(d[j]*A[j-i] for j in range(i,len(d))) for i in range(1,len(d))]
    factor=lcm(*(v.denominator for v in b+d))
    return ([int(v*factor) for v in b],[int(v*factor) for v in d])
def evaluate(d,x,y):
    a=d[-1]
    den=y
    for v in d[-2::-1]:
        a=x*a+v*den
        den*=y
    return a
scale=10**15
def M_bound(pol,i,J,upper):
    if i==J:return scale if upper else 0
    x=(J+i)**2
    y=4*i*J
    a=(J-i)*scale*evaluate(pol[0],x,y)
    b=(J+i)*evaluate(pol[1],x,y)
    assert b!=0
    return max(0,min(scale,-((-a)//b) if upper else a//b))
def radau_bounds(c,n,J):
    pu=construct(c,n,True)
    pl=construct(c,n,False)
    lo,hi=0,-((-scale)//J) # integral from 0 to 1/J at most 1/J
    prev=scale
    for i in range(1,J):
        u=min(prev,M_bound(pu,i,J,True))
        l=M_bound(pl,i+1,J,False)
        assert u>=l
        prev=u
        # Integrate 1/(2u) exactly up to directed rounding.
        a,b=log_bounds(F(i+1,i),18)
        lo+=((scale-u)*a)//2
        hi-=(-((scale-l)*b))//2
    return B0+F(lo,scale),B1+F(hi,scale)
if __name__=='__main__':
    for n in (3,5):
        if 2*n>=len(c):continue
        for J in (512,4096):
            print("degree",2*n,"grid",J,"p",interval(*radau_bounds(c,n,J)))
