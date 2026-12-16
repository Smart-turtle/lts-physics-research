import sys,os
from pathlib import Path
os.chdir(Path(__file__).parent)
sys.path.insert(0,str(Path.cwd().parent))
from verify15 import *
root=Path(__file__).resolve().parent
Z={}
for j,S in enumerate(representatives(15)):
    assert np.array_equal(S,np.load('15.npy')[j])
    if j not in (249,282):Z[str(j)]=np.load(root/'c15'/('%03d.npy'%j))
    else:
        a,b=(6,9) if j==249 else (6,7)
        for s,br in enumerate(((a,b),(b,a))):
            f='branch%d_%02d%02d_2_1.0.npz'%(j,*br)
            d=np.load(f,allow_pickle=False)
            assert np.array_equal(d['branches'],[br]);C=d['gram'];V=d['local'];assert V.shape==(15,15,15)
            print('checking',f,verify_half(S,C,V,br),flush=True)
            prefix=f'{j}_{s}';Z[prefix]=C;Z[prefix+'L']=V
np.savez_compressed(root/'support15.npz',**Z)
