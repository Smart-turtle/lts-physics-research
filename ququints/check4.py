from itertools import product
from fractions import Fraction as Q
F=range(5)
n=0
for a,b,c,d,e in product(range(1,5),F,F,range(1,5),range(1,5)):
    C=(c-3*b*b*pow(8*a,-1,5))%5
    def p(y):
        return a*y**4+b*y**3+c*y*y
    for y in F:
        z=y+(d+e)*3+b*pow(4*a,-1,5)
        assert (p(y)+p(y+d+e)-p(y+d)-p(y+e)-d*e*(12*a*z*z+a*(d*d+e*e)+2*C))%5==0
        n+=1
assert Q(32,5)**2-4*Q(147,10)*Q(6,5)==-Q(148,5)
print(n,'quartic differences passed')
