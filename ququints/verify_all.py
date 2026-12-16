from pathlib import Path
import subprocess,sys,os
if not __debug__:raise RuntimeError('assertions disabled')
root=Path(__file__).resolve().parent
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
for file in ['global/tail.py','local/verify.py','verify1.py','check4.py','cubic/check.py','global/verify15.py','fullrow/verify.py']:
    p=root/file
    print('Running',file,flush=True)
    subprocess.run([sys.executable,'-B',p.name],cwd=p.parent,env=env,check=True)
print('All finite checks passed. No general proof or Lean claim.')
