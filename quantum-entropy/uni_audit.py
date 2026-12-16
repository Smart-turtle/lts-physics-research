"""Audit dimension-uniform estimates against independent spectral formulas; NumPy only."""
import numpy as np
from nearaudit import rand,herm_func,root,s,apply,base,mask3,tangent,coefficient,filter_state,H,gap
def entropy_terms(X):
    q=np.linalg.norm(X)**2
    if not q:return 0.
    p=np.linalg.svd(X,compute_uv=False)**2/q
    p=p[p>0]
    return -q*(p@np.log(p))
def logp(P):
    return herm_func(P,lambda x:np.log(np.maximum(1e-100,x)))
def entropy_svd(X):
    p=np.linalg.svd(X,compute_uv=False)**2
    p=p[p>0]
    return -p@np.log(p)
def fix_mass(x):
    return x*1./np.linalg.norm(x)
def htest(rng,n,kind):
    logs=np.sort(rng.uniform(-200.,-1.,n))[::-1]
    logs[0]=-1
    p=np.exp(logs)
    p/=p.sum()
    N=rand(rng,(n,n))
    if kind==1:
        N=np.diag(np.sqrt(p))[::-1].copy()
    if kind==2:
        N=fix_mass(np.tril(N,-1))
    if kind==3:
        N=fix_mass(N*np.sqrt(p)[:,None]+N.T.conj()*np.sqrt(p)[None,:])
    u=np.sqrt(p)
    W=(u[:,None]*N.T.conj()+N*u[None,:])
    r=np.log(p)
    a,b=r[:,None]-r[None,:],p[:,None]-p[None,:]
    K=a/(b+np.eye(n))+np.diag(1./p)
    q=-np.sum((1+r[:,None])*abs(N)**2)-.5*np.sum(K*abs(W)**2)
    m=np.triu(abs(N)**2).sum(axis=1)+np.tril(abs(N)**2,-1).sum(axis=0)
    e=entropy_terms(N)
    sv=np.linalg.svd(N,compute_uv=False)**2
    mono=np.cumsum(np.concatenate((sv,np.zeros(n)))-np.repeat(sorted(m,reverse=True),2)*.5)
    assert min(mono)>-1e-10
    assert q>=-r@m-3.00000001
    assert q>=e-3.7
    t=10**rng.uniform(-3,-.2)
    M=np.diag(u)
    deriv=-2*np.real(((1+r)*u)@np.diag(N))
    k=(entropy_svd(M+t*N)-entropy_svd(M)-t*deriv)/t**2-e
    assert k> -6
    return q-e,k
def response(x,O,i):
    n,m,r=x.shape
    w=x.reshape(n*m,-1)
    b=x.transpose(1,0,2).reshape(m,-1)
    D=logp(w@w.T.conj())-np.kron(np.eye(n),logp(b@b.T.conj()))
    Y=apply(O,x,i).reshape(n*m,-1)
    return 2*np.real(np.vdot(Y,D@w))
def dtest(rng,d):
    n,m=2,d
    x=fix_mass(rand(rng,(n,m,n*m))*np.geomspace(1,1e-5,m)[None,:,None])
    y=x+rand(rng,x.shape,2.e-4)
    out=[]
    for i in [0,2]:
        O=rand(rng,(x.shape[i],)*2)
        O+=O.T.conj()
        O/=np.linalg.norm(O,ord=2)
        v=response(x,O,i);w=response(y,O,i)
        ratio=abs(v-w)/np.linalg.norm(y-x)
        out.append(ratio)
        assert ratio<32
        t=3e-5
        def evalf(t):
            z=y+t*apply(O,y,i)
            return entropy_svd(z.transpose(1,0,2).reshape(m,-1))-entropy_svd(z.reshape(n*m,-1))
        assert abs((evalf(t)-evalf(-t))/(2*t)-w)<1.e-5
    return max(out)
def regtest(rng,d):
    X=rand(rng,(d,d//2))
    Y=rand(rng,(d,d))
    C=rand(rng,(d,d))
    T=Y@Y.T.conj()+C@C.T.conj()
    Y=Y@Y.T.conj()
    h=10**rng.uniform(-7.,-1.)
    M=X@X.T.conj(); X+=np.sqrt(h)*C[:,:d//2]
    Z=X@X.T.conj()
    diff=((s(Z+h*Y)-s(Z))/h+np.trace(logp(M+h*T)@Y)).real
    assert abs(diff)<8.,diff
    return abs(diff)
def ranktest(rng,k):
    # Increase the output and environment dimensions together keeping the three-party state fixed.
    sizes=((1,2),(1,1),(2,1))
    z,l=base(rng,sizes,k,0)
    masks=[a[:,:,:,None,None] for a in mask3(l)]
    T=tangent(z,l)
    v=rand(rng,z.shape)*np.logical_or.reduce(masks)
    v-=(T@(T.T.conj()@v.ravel())).reshape(z.shape)
    v=fix_mass(v)
    ans=[]
    for h in [4e-4,1e-7]:
        y=z+np.sqrt(h)*v
        # RHS of the combined bound prior to including ACD terms.
        M=[np.linalg.norm(z[l[0]==i])**2 for i in range(2)]
        hz=-np.dot(M,np.log(M))
        X=H(y,'bc')+H(y,'bd')-H(y,'bcd')-H(y,'ab')-hz+H(z,'a')
        ans.append(X/(h*np.log(1/h)))
        assert X>=-1.5*h*np.log(1/h)
    return min(ans)
def main():
    if not __debug__:raise RuntimeError('enable checks')
    rng=np.random.default_rng(19945)
    K=[htest(rng,n,kind) for n in (2,5,14,37,72) for kind in range(4) for _ in range(8)]
    a=[dtest(rng,d) for d in (2,4,9,18,35,65) for _ in range(4)]
    b=[regtest(rng,d) for d in (2,3,5,9,26,50) for _ in range(12)]
    z=[ranktest(rng,k) for k in [2,3,8,17,33] for _ in range(3)]
    print('Hessian and integrated bound cases, minimum residuals',len(K),np.min(K,axis=0))
    print('conditional gradients, observed max Lipschitz quotient',2*len(a),max(a))
    print('weighted logarithm checks, max scaled error',len(b),max(b))
    print('fourth-system comparisons, minimum scaled gap',2*len(z),min(z))
if __name__=='__main__':main()
