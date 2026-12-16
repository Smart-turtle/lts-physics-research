"""Boundary cases: the real relative shift can exceed half the period."""
import check15 as c
from itertools import combinations
from fractions import Fraction as F
from local15 import h
def test():
    c.D,c.B,c.table=c.read()
    shapes=sorted({tuple(sorted(s)) for w in c.shapes() for l,s in w})
    assert len(shapes)==12
    near=far=alias=collisions=0
    for s in shapes:
        for t in shapes:
            a,na=c.window(s);b,nb=c.window(t)
            for d in c.ball(2*c.R):
                u=tuple(c.add(x,d) for x in t)
                near_now=all(c.dist(c.sub(x,y))<=4 for x in s for y in u)
                same=c.center(d)==d
                if near_now:
                    assert same
                    near+=1
                    cross=sum(z*b.get(c.sub(p,d),0) for p,z in a.items())
                    num,den=c.adjust(s,t,c.red(d))
                    assert cross>0 and num*cross*10**12==den*na*nb
                else:
                    far+=1
                    p,q=next((x,y) for x in s for y in u if c.dist(c.sub(x,y))>4)
                    pts=set(s+u)
                    assert len(pts)==len(s)+len(t)
                    assert {x for x in pts if c.dist(c.sub(x,p))<=2}==set(s)
                    assert {x for x in pts if c.dist(c.sub(x,q))<=2}==set(u)
                    if not same:alias+=1
                if len({c.red(x) for x in s+u})!=len(set(s+u)):
                    collisions+=1
                    assert not near_now and not any(c.sub(p,d) in b for p in a)
    w,_=c.window((c.ZERO,))
    def dot(k):return sum(a*w.get((p[0]-k,p[1]),0) for p,a in w.items())
    assert c.red((14,0))==c.red((-1,0)) and 0<dot(14)<dot(-1)
    assert dot(15)==0
    print('checked',near,'near,',far,'far,',alias,'far with noncentral anchor shift,',collisions,'collisions with zero overlap')
    print('same residue, distinct raw window overlaps',dot(14),dot(-1),'first full repetition',dot(15))
    # Non-passing cases must be rejected, including a zero last pivot.
    for H in [[[(0,0)]],[[(1,0),(1,1)],[(1,-1),(2,0)]],[[(1,0),(1,1)],[(1,-1),(1,0)]]]:
        try:c.pd(H)
        except AssertionError:pass
        else:raise AssertionError('accepted singular or indefinite matrix')
    # An alteration of the rotational orbit of a pair is visible to stationarity.
    ref=(c.ZERO,(1,0),(0,2))
    Y=('w',ref)
    assert h(('I',()),Y)==0
    vals=[]
    for sq in [1,3,4]:
        new=[e for e in c.table if len(e)==1 and c.norm(c.center(c.sub(*e[0])))==sq]
        for e in new:c.table[e]+=1
        vals.append(h(('I',()),Y))
        for e in new:c.table[e]-=1
    assert any(vals) and h(('I',()),Y)==0
    print('stationarity changes after adding one numerator unit to pair orbits',vals)
if __name__=='__main__':test()
