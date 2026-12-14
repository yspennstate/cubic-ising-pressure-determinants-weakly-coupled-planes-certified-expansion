"""A lower pressure bound. Integer counts are independently produced by C00-loops.cpp."""
from fractions import Fraction as F
from math import factorial
from runpy import run_path
from pathlib import Path
helpers=run_path(str(Path(__file__).with_name('C00-cert.py')))
log_bounds,interval=helpers['log_bounds'],helpers['interval']
t=F(5,23)
a={4:3,6:22,8:207,10:2412,12:31754,14:452640,16:6840774}
base=log_bounds(F(2))[0]+3*(log_bounds(F(14,9))[0]/2+log_bounds(F(23,28))[0])
B=sum(j*a[j]*t**j for j in a)
phi=lambda x:sum((-x)**k/factorial(k+1) for k in range(16))
lower=base+sum(a[j]*t**j*phi(B*F(2*j+1,3)) for j in a)
print("base",interval(base,base),"B",interval(B,B),"lower",interval(lower,lower))
