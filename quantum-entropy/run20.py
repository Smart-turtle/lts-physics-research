"""Local reproducibility checks. The analytic arguments still need human review."""
from pathlib import Path
import os,sys,subprocess,time
def check():
    if not __debug__:raise RuntimeError("disable -O and PYTHONOPTIMIZE")
    env=os.environ.copy()
    for k in ('PYTHONPATH','PYTHONHOME','PYTHONSTARTUP','PYTHONOPTIMIZE'):
        env.pop(k,None)
    for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
        env[k]='1'
    env['PYTHONUTF8']='1'
    root=Path(__file__).resolve().parent
    t0=time.perf_counter()
    stages='audit20 auditchan nearaudit uni_audit boundaudit idleaudit labelaudit'.split()
    for name in stages:
        print('Checking',name,flush=True)
        subprocess.run([sys.executable,'-B',name+'.py'],cwd=root,env=env,check=True)
    print('All',len(stages),'local checks passed in',round(time.perf_counter()-t0,2),'seconds')
    print('These checks do not decide the full four-party inequality.')
if __name__=="__main__":check()
