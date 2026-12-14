"""Rigorous supplementary bounds at x=exp(-2K)=9/14 from a periodic tube and face basis."""
from fractions import Fraction as F
from math import factorial
from runpy import run_path
from pathlib import Path
helpers=run_path(str(Path(__file__).with_name('C00-cert.py')))
log_bounds,interval=helpers['log_bounds'],helpers['interval']
def logs(x):
    n=0
    while x>2:
        n+=1
        x/=2
    a,b=log_bounds(x)
    c,d=log_bounds(F(2))
    return a+n*c,b+n*d
K0,K1=[v/2 for v in logs(F(14,9))]
t=F(5,23)
base=logs(F(2))[0]+3*(K0+logs(F(23,28))[0])
lower=base+2*logs(1+t**4)[0]
print("lower",interval(lower,lower))
L=4
n=L*L
size=1<<n
edges=[(L*j+i,L*j+(i+1)%L) for j in range(L) for i in range(L)]
edges.extend((L*j+i,L*((j+1)%L)+i) for j in range(L) for i in range(L))
intra=[14**(2*n-d)*9**d for d in range(2*n+1)]
diag=[intra[sum(((s>>i)^(s>>j))&1 for i,j in edges)] for s in range(size)]
def transfer(v):
    w=v[:]
    for i in range(n):
        b=1<<i
        for k in range(0,size,2*b):
            for j in range(k,k+b):
                a,c=w[j],w[j+b]
                w[j]=14*a+9*c
                w[j+b]=9*a+14*c
    return [a*b for a,b in zip(diag,w)]
v=[1]*size
for k in range(1,25):
    w=transfer(v)
    if k in (4,8,12,16,20,24):
        r=max((a+b-1)//b for a,b in zip(w,v))
        print(k,r,interval(*(3*K1+s/n for s in logs(F(r,14**(3*n))))))
    shift=max(w).bit_length()-120
    v=[1+(a>>shift) for a in w]
