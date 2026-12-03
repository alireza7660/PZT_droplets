"""Rebuild or verify the categorised PZT result package."""
from pathlib import Path
import sys,argparse
sys.dont_write_bytecode=True
sys.path.insert(0,str(Path(__file__).resolve().parent/'Analysis_Code'))
from workflow import run,verify,notebook
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');p.add_argument('--check-numerics',action='store_true');p.add_argument('--notebook-only',action='store_true');a=p.parse_args()
    if a.verify or a.check_numerics:print(verify(a.check_numerics))
    else:
        if not a.notebook_only:run()
        notebook()
