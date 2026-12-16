"""Second arithmetic check via interpolation of scaled values at integer nodes."""
from pathlib import Path
from fractions import Fraction as Q
import json

def sample(v,x):
    return sum(a*x**i for i,a in enumerate(v))
def integrate(values):
    # Newton basis prod_{k=0}^{j-1} (x-k)/(k+1)
    coeff=[Q(1)]
    r=Q(0)
    while values:
        r+=values[0]*sum(a/(i+1) for i,a in enumerate(coeff))
        j=len(coeff)-1
        coeff=[(a-j*b)/(j+1) for a,b in zip([Q(0)]+coeff,coeff+[Q(0)])]
        values=[b-a for a,b in zip(values,values[1:])]
    return r
def transform(data,x):
    v=[sample(row,x) for row in data]
    z=[]
    while v:
        z.append(v[0])
        v=[a+b for a,b in zip(v,v[1:])]
    return z
def check():
    obj=json.loads(Path(__file__).with_name('certificate.json').read_bytes())
    d=obj['scale']
    C=obj['coefficients']
    assert len(C)==38 and all(len(row)==13 for row in C)
    for x in range(13):
        y=transform(C,x)
        assert y[0]==d
        for b in transform(C,-x):
            assert b==y[0]
            y=[2*a-c for a,c in zip(y,y[1:])]
    Y=[transform(C,2*x-1) for x in range(26)]
    R=[integrate([2*(1-x)*Q(y[m],d)**2 for x,y in enumerate(Y)])*Q(4,3)**m for m in range(38)]
    assert R[0]==1 and max(R[1:])==R[7]<Q(99999,100000)
    print('Independent Newton check passed, exact worst ratio',R[7])
if __name__=='__main__':check()
