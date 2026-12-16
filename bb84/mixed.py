import json
from fractions import Fraction as Q
from math import comb
from pathlib import Path
def moments(c,d):
    return sum(Q(a*b*(-1)**(i+j),1+i+j+(i+j)%2) for i,a in enumerate(c) for j,b in enumerate(d))
def verify(obj):
    A,U=obj['rows']
    scale=obj['scale']
    n=len(A)-1
    R=Q(11547005384,10**10)
    assert 3*R**2>4 and n>=38 and scale>0
    def pol(C,constant):
        assert len(C)==n+1 and C[0][0]==constant
        assert all(v==0 for v in C[0][1:])
        l=len(C[0])
        assert all(len(row)==l and all(isinstance(v,int) and ((i+j)%2==0 or v==0) for i,v in enumerate(row)) for j,row in enumerate(C))
        return [[sum(comb(m,j)*C[j][i] for j in range(m+1)) for i in range(l)] for m in range(n+1)]
    a=pol(A,scale)
    u=pol(U,0)
    assert len(a[0])==len(u[0])
    D=[0]; B2=[0]
    for m in range(1,n+1):
        q=[x+m*y for x,y in zip(a[m],u[m])]
        d=(R**(2*m)*moments(q,q)+R**(2*m-1)*m*(n-m+1)*moments(u[m-1],u[m-1]))/scale**2
        b=R**(4*m+1)*(n-m)*(m+1)*(moments(q,u[m])/scale**2)**2
        D.append(d);B2.append(b)
    pivot=Q(1)
    # round each Schur pivot down, then use its reciprocal as an upper bound
    for j in range(1,n+1):
        pivot=(Q(99999,100000)-D[j]-B2[j-1]/pivot)
        pivot=Q(int(pivot*10**20),10**20)
        assert pivot>0,(j,float(pivot),float(D[j]))
    print('verified mixed certificate for n =',n)
if __name__=='__main__':
    verify(json.loads(Path(__file__).with_name('mixed.json').read_bytes()))
