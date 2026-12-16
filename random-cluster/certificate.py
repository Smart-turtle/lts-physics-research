"""Exact Bernstein certificate on four arm parameters and the split link."""
from model18 import *
import numpy as np
def poly(k,j):
    data=table(k,j,128,4)
    lam=128 if k==2 else 64
    T=np.zeros((3,)*5,dtype=object)
    for a,(z,s,l) in data.items():
        for b,(v,t,h) in data.items():
            c=tuple(x+y for x,y in zip(a,b))
            pen=sum(1 if x==y else -1 for x,y in zip(a[1:],b[1:])) if c[0]==0 else int(c[0]==2)
            T[c]+=16*(z*t+lam**2*l*h-pen)
    for idx in np.ndindex(T.shape):
        div=2**idx[1:].count(1)
        assert T[idx]%div==0
        T[idx]//=div
    return T
def detpos(A):
    def det(B):
        if len(B)==1:return B[0][0]
        return sum((-1)**i*v*det([x[:i]+x[i+1:] for x in B[1:]]) for i,v in enumerate(B[0]))
    return all(det([r[:m] for r in A[:m]])>0 for m in range(1,5))
def mid(D):
    D=D.copy()
    for j in range(D.ndim):D=D[0]+2*D[1]+D[2] if D.shape[0]==3 else D[0]+D[1]
    return int(D)
def middle(D):
    return mid(D)==0 and all(mid(np.diff(D,axis=i))==0 for i in range(4))
def hessian(D):
    ret=[]
    for i in range(4):
        row=[]
        for j in range(4):
            a=np.moveaxis(D,i,0)
            b=np.moveaxis(np.stack([2*a[1]-2*a[0],a[2]-a[0],2*a[2]-2*a[1]]),0,i)
            c=np.moveaxis(b,j,0)
            row.append(np.moveaxis(np.stack([2*c[1]-2*c[0],c[2]-c[0],2*c[2]-2*c[1]]),0,j))
        ret.append(row)
    return all(detpos([[ret[i][j][p] for i in range(4)] for j in range(4)]) for p in np.ndindex(D.shape))
def restrict(a,axis,left,right,b):
    x,y,z=np.moveaxis(a,axis,0)
    def at(p,r):return ((b-p)*(b-r))*x+((b-p)*r+(b-r)*p)*y+p*r*z
    return np.moveaxis(np.stack([at(left,left),at(left,right),at(right,right)]),0,axis)
def split(a,axis):
    x,y,z=np.moveaxis(a,axis,0)
    m=x+2*y+z
    return [np.moveaxis(c,0,axis) for c in (np.stack([4*x,2*(x+y),m]),np.stack([m,2*(y+z),4*z]))]
def union(A):
    a,b,c=A.reshape(3,-1)
    for x,y,z in zip(a,b,c):
        if x<=0 or z<=0 or (y<0 and y*y>=4*x*z):return False
    return True
def check(k,j,N):
    T=poly(k,j);assert middle(T[0])
    box=[(0,N//2-1),(N//2-1,N//2+1),(N//2+1,N)]
    def res(steps):
        C=T
        for i,h in enumerate(steps):C=restrict(C,i+1,*box[h],N)
        return C
    C=res([1]*4)
    if not (C[1].min()>0 and C[2].min()>0 and hessian(C[0])):
        print('central failed',k,j,N,flush=True);return False
    print('central verified',k,j,N,flush=True)
    cnt=[0,0]
    def visit(c,w,d,root):
        if union(c):
            cnt[0]+=1
            cnt[1]=max(cnt[1],d)
            return
        if d>=75:raise ValueError((k,j,root,'too deep',w))
        a=w.index(max(w)); w=[2*x for x in w];w[a]//=2
        for b in split(c,a+1):visit(b,w,d+1,root)
    for root in product(range(3),repeat=4):
        if root==(1,1,1,1):continue
        visit(res(root),[box[i][1]-box[i][0] for i in root],0,root)
    print('whole cube verified',k,j,N,'boxes, depth',cnt,flush=True)
    return True
if __name__=='__main__':
    for k,j in [(2,1),(2,2),(3,1)]:
        assert check(k,j,32)
