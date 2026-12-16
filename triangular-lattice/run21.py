from pathlib import Path
from time import perf_counter
import subprocess,sys
if not __debug__:raise RuntimeError("assertions required")
here=Path(__file__).resolve().parent
t=perf_counter()
for task in ('geo21','verify27','spincheck','check15','local15','edgecases'):
    print('---',task,flush=True)
    subprocess.run([sys.executable,'-B',task+'.py'],cwd=here,check=True)
print('PASS 6 groups in',round(perf_counter()-t,2),'s')
