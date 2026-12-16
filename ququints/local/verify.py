from itertools import product
from fractions import Fraction as F
from math import isqrt
from collections import Counter

def upper(x):
    y=F(x)
    n = 10**10
    z = F(isqrt((y.numerator*n*n)//y.denominator)+1,n)
    assert z*z>y
    return z

def check(n,lin2):
    d=1+F(1,n)
    bound=upper(2)*(2*d-F(13,6*n)/d)+upper(F(1,n))*(10*upper(2)+upper(24*(16+2*d*d))+F(25,n))+F(20,n)*upper(F(29,5))
    print(n, float(bound), float(lin2))
    assert (bound+F(1,500))**2<lin2

def histogram():
    V=list(product(range(5),repeat=2))[1:]
    tally=Counter()
    for a,b,c,d in product(range(5),repeat=4):
        maps=[(x,y,(a*x+b*y)%5,(b*x+c*y)%5,(c*x+d*y)%5) for x,y in V]
        if any((A*C-B*B)%5==0 for x,y,A,B,C in maps):
            continue
        bins=[]
        for s,t in V:
            counts=[0]*5
            for x,y,A,B,C in maps:
                inv=pow(A*C-B*B,-1,5)
                u,v=(C*s-B*t)*inv,(A*t-B*s)*inv
                assert (A*u+B*v-s)%5==(B*u+C*v-t)%5==0
                counts[(s*(x+u)+t*(y+v))%5]+=1
            h,i,j,k,l=counts
            assert i==l and j==k
            # 4 K = 4h-2i-2j + 2(i-j) sqrt(5)
            bins.append((4*h-2*i-2*j,2*(i-j)))
        if all((x+24>=0 and y>=0) or (x+24>=0 and (x+24)**2>=5*y*y) or (y>=0 and (x+24)**2<=5*y*y) for x,y in bins):
            tally['K >= -6']+=1
        else:
            tally['K >= -1-3sqrt(5)']+=1
        for x,y in bins:
            # x+4+(y+12)sqrt(5)>=0
            p,r=x+4,y+12
            assert (p>=0 and r>=0) or (p>=0 and p*p>=5*r*r) or (r>=0 and 5*r*r>=p*p)
    print(tally)
    assert sum(tally.values())==240 and tally['K >= -6']==80

if __name__=='__main__':
    histogram()
    check(75,84-12*upper(5))
    check(64,64)
