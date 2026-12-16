from check15 import *

def verify_half(S,gram,loc,branch):
    n=len(S)
    assert loc.dtype==np.int64 and loc.shape==(n,n,n)
    assert np.array_equal(loc,loc.transpose(0,2,1))
    pd(loc)
    def extra(R):
        # (|z_a|^2-|z_b|^2) sum_k |z_k|^2 p^t L_k p, p_j=|z_j|^2
        a,b=branch;assert 0<=a<n and 0<=b<n and a!=b
        for k,i,j in it.product(range(n),repeat=3):
            x=tuple(sorted((a,k,i,j)));y=tuple(sorted((b,k,i,j)))
            R[x,x]-=int(loc[k,i,j]);R[y,y]+=int(loc[k,i,j])
    return n+check(S,gram,extra)

def main():
    if not __debug__:raise RuntimeError('Run with assertions enabled')
    root=Path(__file__).resolve().parent
    L=list(representatives(15));assert len(L)==319
    count=0
    with np.load(root/'support15.npz',allow_pickle=False) as data:
        assert len(data.files)==317+4*2
        for j,S in enumerate(L):
            if j not in (249,282):count+=check(S,data[str(j)])
            else:
                a,b=(6,9) if j==249 else (6,7)
                for s,br in enumerate(((a,b),(b,a))):
                    prefix=f'{j}_{s}'
                    count+=verify_half(S,data[prefix],data[prefix+'L'],br)
                print('both halves verified for',j,flush=True)
    print('Verified all',len(L),'orbits covering',math.comb(25,15),'supports.',count,'positive definite matrices. Lower bound',T,'/',D)
if __name__=='__main__':main()
