from fractions import Fraction as Q
from math import factorial
# h = 1 by scaling. Integrals of 3 t^2 / b^3 and 3(b-t)^2 / b^3 on [0,b].
def inc(k):
    return 3*Q(4,3)**k/(k+3)
def dec(k):
    return Q(3*4**k,4**3)*(Q(4**3,k+1)-Q(2*4**3,k+2)+Q(4**3,k+3))
for f,v in [(inc,Q(1,15)),(dec,Q(3,5))]:
    assert f(0)==1 and f(1)==1 and f(2)-1==v
# Machin's identity, alternating series with rational endpoints
def atan(x,n):
    return sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n))
lo=16*atan(Q(1,5),6)-4*atan(Q(1,239),3)
assert lo>Q(314159,100000)
t=lo/26
upper=3*(1-t*t/2+t**4/24)**13
assert upper<Q(2728,1000)
print('Second moments and upper rounding verified',float(upper))
