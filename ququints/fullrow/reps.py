from itertools import product
from collections import Counter
from pathlib import Path
F=range(5)
def reps():
    seen=set()
    for a in product(F,repeat=5):
        if len(set(a))==1 or a in seen: continue
        for r,h in product(range(1,5),F):
            seen.add(tuple(a[(r*i+h)%5] for i in F))
        I=[i for i,t in enumerate(a) if t][:2]
        for b in product(F,repeat=5):
            if any(b[i] for i in I):continue
            if next((t for t in b if t),1)!=1: continue
            yield a,b
    assert len(seen)==3120
if __name__=='__main__':
    L=list(reps())
    print(len(L),Counter(a.count(0) for a,b in L))
    Path('ab.bin').write_bytes(b''.join(bytes(a+b) for a,b in L))
