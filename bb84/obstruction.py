from fractions import Fraction as Q
from pathlib import Path
from math import comb,isqrt
import json
W=[0]+json.loads(Path(__file__).with_name('weights.json').read_bytes())
def bound(n):
    radius=Q(27,25)
    assert 3*radius**4>4
    e=[Q(0)]*39
    for j in range(1,39):
        M=n-38
        for a in range(j+1):
            b=j-a
            L=M if a*b==0 else M//2
            e[j]+=Q(comb(j,a),isqrt(comb(L,a)*comb(L,b)))*radius**j
    g=[w*Q(3,4)**m for m,w in enumerate(W)]
    eps=[sum(comb(m,j)*e[j] for j in range(m+1)) for m in range(39)]
    return sum(w*(1+x)**2 for w,x in zip(g,eps))/sum(g)
if __name__=='__main__':
    assert len(W)==39
    u=bound(300000000)
    assert u<Q(2501,2500)
    print('upper ratio for the linear construction',float(u))
