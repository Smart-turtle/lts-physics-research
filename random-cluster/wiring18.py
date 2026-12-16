"""Independent checks of the oscillation bound failure for the abstract distributions."""
from fractions import Fraction as F
from pathlib import Path
import json
from law18 import blocks
def data(k):
    d=json.loads(Path('law%d.json'%k).read_bytes())
    return [(x,F(d['large'].get(''.join(map(str,x)),d['default']))) for x in blocks]
def wire(law,sites,a,b):
    Z=T=U=F(0)
    for pi,w in law:
        c={pi[s] for s in sites}
        Z+=w*2**(len(c)-1)
        T+=w*2**(len(c)-1)*int(pi[a]==pi[b] or pi[a] in c and pi[b] in c)
        U+=w*2**(len(c)-1)*int(pi[a] in c)
    return T/Z,U/Z
def check(k):
    law=data(k)
    a,b=4,5
    sites=[0,1 if k==2 else 3]
    x0=wire(law,[0],a,b)[0]
    x1,g=wire(law,sites,a,b)
    ps=sum(wire(law,[s],a,b)[1] for s in sites)
    assert x0==F(1,2)
    assert x1-x0==(F(1,3200) if k==2 else -F(1,6400))
    assert ps==F(2*877,15*2**34)
    assert abs(x1-x0)>20000*ps
    print(k,'wire',sites,'change',x1-x0,'hit',g,'sum of two direct connections',ps)
if __name__=='__main__':
    check(2)
    check(3)
