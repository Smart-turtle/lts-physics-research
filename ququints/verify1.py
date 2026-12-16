# Evaluate the actual binary floating point vector as exact Gaussian integers,
# before normalization. Parseval eliminates fifth roots of unity.
from pathlib import Path
import json
def add(i,j):
    return (i//5+j//5)%5*5+(i%5+j%5)%5
def mul(a,b):
    u,v=a;x,y=b
    return (u*x-v*y,u*y+v*x)
def star(a):return a[0],-a[1]
def sq(a):return a[0]**2+a[1]**2
def verify(coords):
    assert len(coords)==25
    norm=sum(sq(x) for x in coords)
    assert norm>0
    P=0
    for u in range(25):
        h=[mul(coords[i],star(coords[add(i,u)])) for i in range(25)]
        for k in range(25):
            a=b=0
            for i in range(25):
                x,y=mul(h[i],star(h[add(i,k)]))
                a+=x;b+=y
            P+=a*a+b*b
    return 625*P-49*norm**4,625*norm**4
if __name__=='__main__':
    v=json.loads(Path(__file__).with_name('gaussian.json').read_bytes())
    d,t=verify(v)
    print('numerator',d,'denominator',t,'approx gap',d/t)
    assert d>0
