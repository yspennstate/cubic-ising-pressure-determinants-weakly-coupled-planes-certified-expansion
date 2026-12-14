"""Exact strong-field cosine moments from rectangular boxes, standard Python."""
from functools import lru_cache
from itertools import product, combinations_with_replacement
from fractions import Fraction as F
from math import prod
import sys
P,Q=9,14
D=Q**6
M=int(sys.argv[1]) if len(sys.argv)>1 else 8
@lru_cache(maxsize=None)
def logbox(dims):
    a,b,c=dims
    if a<=0:return (0,)*(M+1)
    state={0:[1]+[0]*M}
    for k,j,i in product(range(c),range(b),range(a)):
        l=j*a+i
        prev= (1<<l if k else 0) | (1<<(l-a) if j else 0) | (1<<(l-1) if i else 0)
        nxt={}
        for mask,row in state.items():
            e=6-2*(mask&prev).bit_count()
            factor=P**e*Q**(6-e)
            zero=mask&~(1<<l)
            one=mask|(1<<l)
            lo=nxt.setdefault(zero,[0]*(M+1))
            hi=nxt.setdefault(one,[0]*(M+1))
            for r,x in enumerate(row):
                if not x:continue
                lo[r]+=x
                if r<M:hi[r+1]+=factor*x
        state=nxt
    p=list(map(sum,zip(*state.values())))
    g=[0]*(M+1)
    for j in range(1,M+1):
        g[j]=j*p[j]-sum(g[i]*p[j-i] for i in range(1,j))
    return tuple(g)
def main():
    c=[0]*(M+1)
    for abc in combinations_with_replacement(range(1,M+1),3):
        if sum(abc)>M+2: continue
        n={1:1,2:3,3:6}[len(set(abc))]
        for disp in product(range(3),repeat=3):
            dims=tuple(sorted(x-d for x,d in zip(abc,disp)))
            y=logbox(dims)
            coeff=n*prod((1,-2,1)[d] for d in disp)
            for j in range(1,M+1):c[j]-=coeff*y[j]
    print(1)
    for j in range(1,M+1):print(F(c[j],D**j))
if __name__=='__main__':main()
