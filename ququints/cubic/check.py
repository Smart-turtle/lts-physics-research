"""Exact finite check for row-cubic phases over F5. Pure Python, no floats."""
from itertools import product, combinations
from functools import lru_cache
from math import isqrt
F = range(5)
def check(ok):
    if not ok:
        raise ArithmeticError("certificate failed")

def phase(a, b, c):
    return tuple((a*y**3+b*y*y+c*y)%5 for y in F)
phases = list(map(lambda v: phase(*v), product(F, repeat=3)))

# The list for label (a,b,c) is indexed by 25a+5b+c. For j=1,2 and k
# arbitrary, each signed difference of two row derivatives has 5 samples.
@lru_cache(None)
def entry(r, s):
    a,b=phases[r],phases[s]
    blocks=[]
    for j in (1,2):
        for k in F:
            count=[0]*5
            for y in F:
                d=b[(y+k+j)%5]-b[(y+k)%5]-a[(y+j)%5]+a[y]
                count[d%5]+=1
            blocks.append(count)
    # Dot products by radix 256. Any convolution coefficient is bounded
    # by 5 times the total of the other vector (50), so no carry occurs.
    f=bytes(v for block in blocks for v in block)
    g=bytes(block[(i-1)%5]+block[(i+1)%5] for block in blocks for i in F)
    return int.from_bytes(f,'little'), int.from_bytes(f,'big'), int.from_bytes(g,'big')

def canonical():
    # The affine group on rows and multiplication by a nonzero scalar.
    units=range(1,5)
    seen=set()
    for a in product(F,repeat=5):
        if a.count(0)>1 or len(set(a))==1 or a in seen:
            continue
        for s,t,r in product(units,F,units):
            seen.add(tuple((r*a[(s*i+t)%5])%5 for i in F))
        for i,j,k in combinations(F,3):
            # 3 x 3 minor of columns 1,a,t*a.
            det=(a[j]-a[i])*(k*a[k]-i*a[i])-(a[k]-a[i])*(j*a[j]-i*a[i])
            if det%5:
                keep=tuple(t for t in F if t not in (i,j,k))
                break
        else:
            raise ArithmeticError("dependent b shift")
        yield a,keep
    check(len(seen)==4**5-4+5*4**4)

def sign(x,y):
    # sign of x+y sqrt(5)
    if x==0: return (y>0)-(y<0)
    if x*x > 5*y*y: return 1 if x>0 else -1
    return 1 if y>0 else -1

def psd(M):
    # Each step forms the positive pivot times the Schur complement.
    n=5
    for k in range(n):
        a,b=M[k][k]
        s=sign(a,b)
        if s<0: return False
        if not s:
            if any(M[k][j]!=(0,0) for j in range(k+1,n)):
                return False
            continue
        for i in range(k+1,n):
            c,d=M[k][i]
            for j in range(i,n):
                e,f=M[i][j]
                g,h=M[k][j]
                M[i][j]=(a*e+5*b*f-c*g-5*d*h,a*f+b*e-c*h-d*g)
    return True

def test(rows,h):
    records=[entry(rows[t],rows[(t+h)%5]) for t in F]
    M=[[None]*5 for _ in F]
    for i in F:
        u=records[i][0]
        for j in range(i,5):
            _,v,w=records[j]
            n0=(u*v>>392)&255
            n1=(u*w>>392)&255
            n2=250-n0-n1
            # Upper triangle of 50(G_h - J/25).
            M[i][j]=(4*n0-n1-n2-2,n1-n2)
    return psd(M)

def check_zero_rows():
    # w=sqrt(v*(5-k)/k), 0<=v<=4/23. Use v intervals of width 1/(23*1000).
    for k in range(2,5):
        for j in range(4000):
            den=23000
            q=10**6
            top=1+isqrt(q*q*(j+1)*(5-k)//(den*k))
            check(top<q)
            # 4(5-k)k(1-top/q)^4/25 > 2v - 23v^2/2
            check(8*(5-k)*k*(q-top)**4*den**2 > 25*q**4*(4*(j+1)*den-23*j*j))

def main():
    check_zero_rows()
    cases=first=second=0
    for a,(i,j) in canonical():
        cases+=1
        rows=[25*x for x in a]
        for b0,b1,c2,c3,c4 in product(F,repeat=5):
            R=rows.copy()
            R[i]+=5*b0
            R[j]+=5*b1
            R[2]+=c2
            R[3]+=c3
            R[4]+=c4
            if test(R,1): first+=1
            elif test(R,2): second+=1
            else: raise ArithmeticError((a,R))
    check(cases==38 and first+second==38*3125)
    check(4*19**2*23>2*25*23**2)
    print("k=2,3,4: 12000 intervals passed")
    print("a orbits",cases,"h=1",first,"h=2 needed",second,"total",first+second)
if __name__=='__main__':
    main()
