import sys,os,runpy
from pathlib import Path
d=Path(__file__).resolve().parent
if not __debug__:raise RuntimeError('Assertions required')
sys.path.insert(0,str(d))
os.chdir(d)
for s in ['audit_press','law18','check_exact','wiring18']:
    print(s,flush=True)
    runpy.run_path(str(d/(s+'.py')),run_name='__main__')
