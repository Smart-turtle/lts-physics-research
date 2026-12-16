"""Plain Python integer replay. Tensor index a+3b+9c+27d, t coefficients first."""
from itertools import product
from model18 import table
from math import prod
axes=(1,3,9,27)
lines={i:[u for u in range(81) if u//i%3==0] for i in axes}
def tensors(k,j):
    T=table(k,j,128,4)
    lam=128 if k==2 else 64
    D=[[0]*81 for _ in range(3)]
    for u,(Z,S,L) in T.items():
        for v,(z,s,l) in T.items():
            p=u[0]+v[0]
            slot=sum(t*(a+b) for t,a,b in zip(axes,u[1:],v[1:]))
            cost=1 if p==2 else 0 if p==1 else 4-2*sum(x!=y for x,y in zip(u,v))
            D[p][slot]+=(Z*s+lam*lam*L*l-cost)*(1<<(4-sum(x!=y for x,y in zip(u[1:],v[1:]))))
    return D
def op(arr,i,rows):
    out=[0]*81
    for x in lines[i]:
        a,b,c=arr[x],arr[x+i],arr[x+2*i]
        for p,(u,v,w) in enumerate(rows):
            out[x+p*i]=a*u+b*v+c*w
    return out
def restrict(D,i,a,b,n):
    def row(p,q):return ((n-p)*(n-q),p*(n-q)+q*(n-p),p*q)
    R=row(a,a),row(a,b),row(b,b)
    return [op(v,i,R) for v in D]
def deriv(v,i):
    return op(v,i,((-2,2,0),(-1,0,1),(0,-2,2)))
def divfree(M):
    while M:
        z=M[0][0]
        if z<=0:return False
        M=[[z*a-b*row[0] for a,b in zip(row[1:],M[0][1:])] for row in M[1:]]
    return True
def central(D):
    A,B,C=D
    assert min(B)>0 and min(C)>0
    def mid(v):return sum(x*prod(2 if idx//i%3==1 else 1 for i in axes) for idx,x in enumerate(v))
    assert mid(A)==0 and all(mid(deriv(A,i))==0 for i in axes)
    H=[[deriv(deriv(A,i),j) for j in axes] for i in axes]
    for v in range(81):
        M=[[r[v] for r in row] for row in H]
        assert [list(x) for x in zip(*M)]==M and divfree(M)
def verify(k,j):
    D=tensors(k,j)
    box=[(0,15),(15,17),(17,32)]
    def go(A,w,h):
        if all(a>0 and c>0 and (b>=0 or 4*a*c>b*b) for a,b,c in zip(*A)):return 1,h
        assert h<24
        s=w.index(max(w));v=[2*x for x in w];v[s]//=2
        a,n=go(restrict(A,axes[s],0,1,2),v,h+1)
        b,m=go(restrict(A,axes[s],1,2,2),v,h+1)
        return a+b,max(n,m)
    items=[]
    for code in product(range(3),repeat=4):
        T=D
        for i,r in zip(axes,code):T=restrict(T,i,*box[r],32)
        if code==(1,)*4:central(T)
        else:items.append(go(T,[box[x][1]-box[x][0] for x in code],0))
    print('certified',k,j,'peripheral boxes',sum(x for x,y in items),'max depth',max(y for x,y in items))
if __name__=='__main__':
    for k,j in [(2,1),(2,2),(3,1)]:verify(k,j)
