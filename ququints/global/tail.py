from fractions import Fraction as F
r=F(1,13); target=F(49,625); bound=F(7841,100000)
e=bound-r; lam=F(115,1000); w=F(132,10000)
assert e<F(15,10000) and (lam-r)**2>e*F(12,13)
assert w*w>lam*e
L=F(75,1000); H=F(226,100)
assert L**2>32*w*w
assert 24*lam-8*r+8*w<H
assert L**2/(60000000-1)<(bound-target)**2
assert H/(2*(114000-1))<bound-target
print('Tail constants checked',float(e),float(24*lam-8*r+8*w))
