"""Run the complete local proof package. Use python -I run19.py."""
import os
from pathlib import Path
from subprocess import run
import sys
root=Path(__file__).resolve().parent
def main():
    if not __debug__:raise RuntimeError("Please enable assertions")
    env={**os.environ,'PYTHONUTF8':'1'}
    files=['arcproof','one19','lift19','audit19','arm19','auditarm','metric19','split19','auditsplit','twin19','audittwin','cover19','auditbalance','checkcut','cone19','faces19']
    for item in files:
        print('Checking',item,flush=True)
        run([sys.executable,'-I','-B',str(root/(item+'.py'))],check=True,cwd=root,env=env)
    print('Local section and metric checks passed. No unrestricted value of F_min is certified.')
if __name__=='__main__':main()
