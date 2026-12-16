from reps import reps
from pathlib import Path
from itertools import product
from random import Random
import ctypes as C
import time,sys,os,subprocess,shutil,platform,tempfile
def compile_library(where):
    cc=os.environ.get('CC') or shutil.which('clang') or shutil.which('gcc') or shutil.which('cc')
    if not cc and os.name=='nt':
        elan=Path.home()/'.elan/toolchains'
        cc=next(iter(sorted(elan.glob('leanprover--lean4---*/bin/clang.exe'))),None)
    if not cc:raise ValueError('Please set CC to gcc or clang')
    file=Path(where).resolve()/('check.dll' if os.name=='nt' else 'check.so')
    args=[str(cc),'-O3','-shared']
    if os.name!='nt':args+=['-fPIC']
    subprocess.run(args+['check.c','-o',str(file)],check=True)
    return C.CDLL(str(file))
def audit(X):
    rnd=Random(23572)
    f=lambda p,y: (p//25*y**4+p//5%5*y**3+p%5*y**2)%5
    pts=range(5)
    for trial in range(80):
        p=[rnd.randrange(125) for i in pts]
        d=[rnd.randrange(5) for i in pts]
        for h in range(3):
            data=(C.c_int*25)()
            X.getGram((C.c_int*5)(*p),(C.c_int*5)(*d),h,data)
            def delta(t,y,j):
                return (f(p[t],y+j)-f(p[t],y)+d[t]*j)%5
            def phase(t,y,j,k):
                return (delta((t+h)%5,y+k,j)-delta(t,y,j))%5
            for a in pts:
                for b in range(a,5):
                    n=[0]*5
                    for j in [1,2]:
                        for k in pts:
                            u=[phase(a,y,j,k) for y in pts]
                            v=[phase(b,y,j,k) for y in pts]
                            for x,y in product(u,v):n[(x-y)%5]+=1
                    x=200*(5*n[0]-250)-data[5*a+b]
                    y=200*(n[1]+n[4]-n[2]-n[3])
                    def pos(a,b):
                        return (a>=0 and b>=0) or (a>=0 and a*a>5*b*b) or (b>=0 and 5*b*b>a*a)
                    assert pos(1+x,y) and pos(1-x,-y)
    print('3600 Gram entries verified independently',flush=True)
def main():
    os.chdir(Path(__file__).resolve().parent)
    assert __debug__
    raw=list(reps())
    assert len(raw)==6772
    ab=b''.join(bytes(a+b) for a,b in raw)
    assert all(len(a)==len(b)==5 for a,b in raw)
    assert len(ab)==67720
    start=time.time()
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
        X=compile_library(tmp)
        X.run.argtypes=[C.c_char_p,C.c_int,C.c_int,C.POINTER(C.c_int),C.c_int]
        X.getGram.restype=None
        audit(X)
        total=0
        for i in range(0,len(raw),500):
            j=min(len(raw),i+500)
            out=(C.c_int*10)()
            r=X.run(ab,i,j,out,len(out))
            assert r==0,(r,list(out[:min(r,len(out))]))
            total+=(j-i)*78125
            print(j,total,round(time.time()-start,2),flush=True)
        assert total==529062500
        print('OK')
        if os.name=='nt':
            import _ctypes
            _ctypes.FreeLibrary(X._handle)
if __name__=='__main__':main()
