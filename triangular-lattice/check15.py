"""Integer verifier of a separating moment functional. Python >=3.10, standard library only.
No optimization, floating point, numerical Fourier library, or ML input is trusted.
Run in this directory with python -B check15.py.
"""
from collections import Counter
from itertools import combinations,product,permutations
from functools import cache
from pathlib import Path
from math import isqrt
from fractions import Fraction as F
import json

if not __debug__:raise RuntimeError('assertions required')
N=15
R=7
ZERO=(0,0)
def add(x,y):return (x[0]+y[0],x[1]+y[1])
def sub(x,y):return (x[0]-y[0],x[1]-y[1])
def norm(x):return x[0]**2+x[0]*x[1]+x[1]**2
def dist(x):return max(abs(x[0]),abs(x[1]),abs(x[0]+x[1]))
def ball(r):
    return tuple(v for v in product(range(-r,r+1),repeat=2) if dist(v)<=r)
def red(a):return (a[0]%N,a[1]%N)
def center(a):return tuple((x+N//2)%N-N//2 for x in a)
def order(x,y):return (x,y) if x<y else (y,x)
@cache
def sym(a,g):
    x,y=a
    if g>=6:x,y=y,x
    for _ in range(g%6):x,y=-y,x+y
    return red((x,y))
def read():
    D,A,L=json.loads((Path(__file__).with_name('moments15.json')).read_text(encoding='ascii'))
    assert D==2*10**11 and len(A)==6 and len(L)==3620
    b={};table={}
    for i,j,z in A:
        assert 1<=j<=i<=4 and type(z)==int
        b[i,j]=b[j,i]=z
    for z,s in L:
        assert type(z)==int and len(s)<=3
        ss=tuple((tuple(a),tuple(c)) for a,c in s)
        pts=[p for e in ss for p in e]
        assert all(len(p)==2 and all(type(t)==int and 0<=t<N for t in p) for p in pts)
        assert len(set(pts))==len(pts)
        # store all translates pinned at any endpoint, under all 12 symmetries
        for p in (pts or [ZERO]):
            for g in range(12):
                key=tuple(sorted(order(sym(sub(a,p),g),sym(sub(c,p),g)) for a,c in ss))
                assert table.setdefault(key,z)==z
    assert table[()]==D and len(b)==9
    return D,b,table

def get(pairs):
    if not pairs:return D
    p=pairs[0][0]
    return table.get(tuple(sorted(order(red(sub(a,p)),red(sub(c,p))) for a,c in pairs)),0)

# Local tensors. Axes 1,2,3 are X,Y,Z. All odd lengths carry i.
def sg(v):return (-1)**sum(x>y for x,y in combinations(v,2))
axes=(1,2,3)
tens={'s':[(1,(3,))],
      'p':[(1,(a,a)) for a in axes],
      'j':[(1,(1,2)),(-1,(2,1))],
      'q':[(1,(1,2)),(1,(2,1))],
      'w':[(sg(t),t) for t in permutations(axes)],
      'v':[(1,(3,a,a)) for a in axes],
      'r':[(1,(1,3,1)),(-1,(1,1,3)),(1,(2,2,3)),(-1,(2,3,2))],
      'u':[(1,t) for t in permutations(axes)]}

def shapes():
    sets=[[(ZERO,)],[],[]]
    for n in (2,3):
        for s in combinations(ball(2 if n==2 else 1),n):
            if min(s)!=ZERO:continue
            if max(dist(sub(x,y)) for x,y in combinations(s,2))<=(2 if n==2 else 1):sets[n-1].append(s)
    assert [len(s) for s in sets]==[1,9,2]
    for letters in ('pw','sjv','qr','u'):
        ws=[]
        for l in letters:
            n=len(tens[l][0][1])
            for t in sets[n-1]:
                for j in range({'r':2,'v':3}.get(l,1)):
                    ws.append((l,(t[j],)+t[:j]+t[j+1:]))
        yield ws

# Direct Pauli calculation. Every contraction comes from a pairing of
# equal remaining Pauli axes, with its coefficient in the JSON file.
def contracts(L):
    if not L:
        yield ()
        return
    for j in range(1,len(L)):
        if L[0][1]!=L[j][1]:continue
        for pm in contracts(L[1:j]+L[j+1:]):
            yield ((L[0][0],L[j][0]),)+pm
@cache
def reduced(l,m,ids):
    q=Counter()
    for a,x in tens[l]:
        for b,y in tens[m]:
            d=dict(enumerate(x))
            phase=(len(y)%2)-(len(x)%2)
            for j,f in zip(ids,y):
                if j not in d:d[j]=f
                elif d[j]==f:del d[j]
                else:
                    h=d[j]
                    phase+=1 if (h,f) in ((1,2),(2,3),(3,1)) else -1
                    d[j]=6-h-f
            if len(d)%2:continue
            assert phase%2==0
            for p in contracts(tuple(sorted(d.items()))):
                q[p]+=a*b*(1 if phase%4==0 else -1)
    return tuple((p,z) for p,z in q.items() if z)
def value(l,s,m,t):
    pts=[red(x) for x in s]
    idx=[]
    for a in t:
        v=red(a)
        if v not in pts:pts.append(v)
        idx.append(pts.index(v))
    return sum(c*get([(pts[i],pts[j]) for i,j in pm]) for pm,c in reduced(l,m,tuple(idx)))

@cache
def window(s):
    w={}
    for z in ball(R):
        if all(dist(sub(x,z))<=R for x in s):
            w[z]=sum((R+1)**2-norm(sub(x,z)) for x in s)
    assert min(w.values())>0
    return w,isqrt(10**12*sum(t*t for t in w.values()))
@cache
def adjust(s,t,v):
    # All supports are anchored at ZERO, so this is the only possible close lift.
    c=center(v)
    if any(dist(sub(x,add(y,c)))>4 for x in s for y in t):return 1,1
    a,na=window(s);b,nb=window(t)
    dot=sum(w*b.get(sub(x,c),0) for x,w in a.items())
    assert dot>0
    return na*nb,10**12*dot

M=10**14
sites=list(product(range(N),repeat=2))
def round_div(a,b):return (a+b//2)//b if a>=0 else -((-a+b//2)//b)
def kernel(ws):
    v={}
    for i,(l,s) in enumerate(ws):
        for j,(m,t) in enumerate(ws):
            arr=[]
            bias=B[norm(sub(*s)),norm(sub(*t))] if l==m=='p' else 0
            for d in sites:
                y=value(l,s,m,tuple(add(p,d) for p in t))-bias
                a,b=adjust(tuple(sorted(s)),tuple(sorted(t)),d)
                assert abs(y*a)<=1000*b*D
                arr.append(round_div(y*a*M,b*D))
                if i>=j:
                    k=red((-d[0],-d[1]))
                    if j<i:assert v[j,i][k[0]*N+k[1]]==arr[-1]
            v[i,j]=arr
            if i==j:assert all(arr[x*N+y]==arr[(-x%N)*N+(-y%N)] for x,y in sites)
    return v

def mul(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
Q=10**25
def roots():
    d=10**50
    z=(91354545764260089550212757198531717794081045937747,
       40673664307580020775398599034149761292313965106617)
    p=(1,0);u=1;v=[]
    assert z[1]*3>d and z[0]**2+z[1]**2<4*d*d
    for i in range(N):
        v.append(tuple(round_div(t*Q,u) for t in p))
        p=mul(z,p);u*=d
    assert (abs(p[0]-u)+abs(p[1]))*10**46<u
    assert v[0]==(Q,0) and all(v[N-i]==(v[i][0],-v[i][1]) for i in range(1,N))
    assert all(abs(x-Q)+abs(y)>Q//4 for x,y in v[1:])
    return v

def pd(A):
    # Fraction-free Hermitian elimination. Positive pivots prove strict positivity.
    n=len(A)
    prev=1
    assert all(A[i][j]==(A[j][i][0],-A[j][i][1]) for i in range(n) for j in range(n))
    for k in range(n):
        p,t=A[k][k]
        assert p>0 and t==0,('nonpositive',k,p,t)
        for i in range(k+1,n):
            a,b=A[i][k]
            for j in range(k+1,i+1):
                c,d=A[j][k]
                e,f=A[i][j]
                r,x=divmod(p*e-a*c-b*d,prev)
                s,y=divmod(p*f+a*d-b*c,prev)
                assert x==y==0
                A[i][j]=r,s
        prev=p

def check():
    global D,B,table
    D,B,table=read()
    p=[(0,1),(1,1),(0,2)]
    b=[3*get([(ZERO,q)]) for q in p]
    bg=[[D]+b]+[[b[i]]+[B[norm(x),norm(y)] for y in p] for i,x in enumerate(p)]
    pd([[(e,0) for e in row] for row in bg])
    energy=F(3*b[0],4*D)
    assert energy==F(-23391316971,40000000000)
    print('constant sector positive, energy functional',energy,flush=True)
    w=roots()
    phases=[[w[(a*x+b*y)%N] for x,y in sites] for a,b in sites]
    for sector,ws in enumerate(shapes()):
        n=len(ws)
        data=kernel(ws)
        for phase in phases:
            H=[[(0,0)]*n for i in range(n)]
            for i in range(n):
                for j in range(i+1):
                    row=data[i,j]
                    x=round_div(sum(q*p[0] for q,p in zip(row,phase)),Q)
                    y=round_div(sum(q*p[1] for q,p in zip(row,phase)),Q)
                    if i==j:
                        assert y==0
                        x-=4*n*N*N
                    H[i][j]=(x,y)
                    H[j][i]=(x,-y)
            pd(H)
        print('spin rank',sector,'matrix size',n,'verified',len(phases),'frequencies',flush=True)
    print('PASS 1 + 900 exact positive definite matrix tests')
if __name__=='__main__':check()
