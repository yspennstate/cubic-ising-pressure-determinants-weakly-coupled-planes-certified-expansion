"""Independent cluster check through seven occupied sites, no cuboid recursion."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import comb
import sys
N=int(sys.argv[1]) if len(sys.argv)>1 else 7
assert 1<=N<=8
step=(1,-1,64,-64,4096,-4096)
def children(S):
    ss=set(S)
    for a in S:
        for b in step:
            if a+b not in ss:
                T=sorted(S+(a+b,))
                yield tuple(t-T[0] for t in T)
def count(types,S):
    n=len(S)
    graph=[sum(1<<j for j,t in enumerate(S) if t-s in step) for s in S]
    edges=[0]*(1<<n)
    hist=[1]
    for u in range(1,1<<n):
        t=u&(u-1)
        k=(u^t).bit_length()-1
        edges[u]=edges[t]+(graph[k]&t).bit_count()
        hist.append(1<<(9*(25*u.bit_count()+edges[u])))
    for i in range(n):
        for u in range(1<<n):
            if u&(1<<i):hist[u]+=hist[u^(1<<i)]
    for u,h in enumerate(hist):
        types[h]+=(-1)**(n-u.bit_count())
def main():
    types=Counter()
    sets={(0,)}
    for n in range(1,N+1):
        print(n,len(sets),file=sys.stderr)
        for S in sets:count(types,S)
        if n<N:sets={T for S in sets for T in children(S)}
    x=F(9,14)
    c=[0]*(N+1)
    for key,w in types.items():
        if not w:continue
        p=[0]*(N+1)
        for j in range(1,N+1):
            for e in range(3*j+1):
                val=(key>>(9*(25*j+e)))&511
                if val:p[j]+=val*x**(6*j-2*e)
        # Direct log(1+f) series, independent of the box recurrence.
        power=[1]+[0]*N
        for r in range(1,N+1):
            power=[sum(power[j-i]*p[i] for i in range(1,j+1)) for j in range(N+1)]
            for j in range(r,N+1):
                c[j]+=F((-1)**r*w*j,r)*power[j]
    print(1)
    for v in c[1:]:print(v)
if __name__=='__main__':main()
