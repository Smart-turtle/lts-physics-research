import numpy as np,itertools as it
U=np.array(list(it.product(range(5),repeat=2)))
def labels(ar):
 return (ar%5)@np.array([5,1])
plus=labels(U[:,None]+U)
minus=labels(U[:,None]-U)
def features(S):
 f=np.zeros(25,dtype=int); f[S]=1
 h=U[(U[:,0]==0)&(U[:,1]<=2)|(U[:,0]==1)|(U[:,0]==2)]
 d=labels(h); E=np.array([plus[:,d],minus[:,d]])
 M=f[E].prod(axis=0)
 K=M.T@M
 R=np.argwhere(np.triu(K==1,1))
 X=(M[:,R[:,0]]*M[:,R[:,1]]).argmax(axis=0)
 idx=E[:,X[:,None],R].transpose(1,0,2).reshape(-1,4)
 wt=np.where(R[:,0]==0,4,8)
 return K.diagonal(),idx,wt
if __name__=='__main__':
 for n in range(9,16):
  for j in range(4):
   S=np.sort(np.random.choice(25,n,replace=False))
   k,h,w=features(S)
   print(n,k,w.sum(),np.bincount(h.flatten(),weights=w.repeat(4),minlength=25)[S])
