"""Angular upper bounds. Only integer operations.
The signed transfer is the one of PR #300179. See proof.md for derivation.
"""
from functools import lru_cache


P = 1536
L = 10**12
B = 2**20
def up(x,y):
    if y <= 0:
        raise ArithmeticError(y)
    return -(-x//y)

def angular(p=P, steps=5, full=False, start=None):
    # Ray (sin t, cos t) up to a positive factor.
    first = [(i,p) for i in range(p)] + [(p,p-i) for i in range(p+1)]
    if full:
        first += [(v,-u) for u,v in first[1:]]
    mid=len(first)-1
    begin=0 if start is None else mid-start
    rows=[]
    rays = [(-i,j) for i,j in first[:0:-1]]+first
    n = 2*p
    rays = [(i,j,i*i+j*j) for i,j in rays]
    F = [0]*len(rays)
    err = up(L*440,8*p*p)
    for row in range(1,steps+1):
        result = [0]*len(F)
        def fill(lo,hi,mn,mx):
            if hi < lo:
                return
            y = (lo+hi)//2
            w,z,T = rays[y]
            sign = 8 if y<=mid else -1
            best,den,which = -1,1,None
            for x in range(max(mn,y-n),min(mx,y)+1):
                u,v,S = rays[x]
                c,s = u*w+v*z,v*w-u*z
                A,D = u*c,w*S
                val = (3*S*c**4*F[x] +
                       sign*L*c*s*(A*A+A*D+D*D))
                div = S**3
                if u<0<w and c:
                    val = val*v-9*L*c**4*u**3
                    div *= v
                if val*den >= div*best:
                    best,den,which = val,div,x
            if best < 0 or which is None:
                raise ArithmeticError((row,y))
            result[y] = up(best,3*T*T*den)+err
            fill(lo,y-1,mn,which)
            fill(y+1,hi,which,mx)
        fill(begin,2*mid,begin,2*mid)
        F = result
        if full:rows.append(result)
    return [None]+rows if full else F

def verify_short():
    # Six pieces cannot reach pi/2 with nonnegative integral.
    p = P
    h = angular(p,6)
    # Exact comparison with (angle width) * min sin^2,
    # arctan(1/4) >= (1/4)/(1+1/16) = 4/17.
    if h[4*p-p//4]*289 >= 64*L:
        raise ArithmeticError("six pieces endpoint")
    return h[4*p-p//4]

def upper_H(F,u,v,p=P):
    # Interpolate the ray (u,v) linearly in tan or cot.
    mid=(len(F)-1)//2
    a = abs(u)
    neg=v<0
    v=abs(v)
    if a <= v:
        N,R = p*a,v
    else:
        N,R = p*(2*a-v),a
    if neg:
        N=4*p*R-N
    if u<0:
        N = -N
    i,t = divmod(N,R)
    i += mid
    if not t:
        return F[i]
    return up(F[i]*(R-t)+F[i+1]*t,R)+up(240*L,8*p*p)

def first_edge(x):
    # I0(b), b=x/B.
    d = B*B+x*x
    return x*B*(d*d+B*B*d+B**4),3*d**3

def outer(F):
    @lru_cache(maxsize=200000)
    def corner(x,y):
        # F(b,k) = H / D^2 - I0 - [c^3 - (a/D)^3]/(3d)
        # For a<0 the last cube is replaced by 8 |a/D|^3.
        e,g = B*B+x*x,B*B+y*y
        a,d = B*B-x*y,x+y
        if not d:
            return upper_H(F,1,0)
        D = e*g
        h = upper_H(F,a,d*B)
        m,n = first_edge(x)
        z = (a**3 if a>=0 else 8*(-a)**3)
        return (up(B**8*h,D**2)-L*m//n
              - L*B**7*(g**3-z)//(3*d*D**3))
    def f(x,y,r):
        return (max(corner(x,y),corner(x+r,y),corner(x,y+r),corner(x+r,y+r))
                +up(160*L*r*r,B*B))
    return f
