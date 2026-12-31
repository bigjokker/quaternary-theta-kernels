"""Run in a fresh Sage Python process. No package inputs will be overwritten."""
from pathlib import Path
import argparse, json, tempfile, subprocess, sys, os
HERE=Path(__file__).resolve().parent
def load(p):
    return json.loads(p.read_text(encoding='utf8'))

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--only',choices=('brandt','toric','all'),default='all')
    args=ap.parse_args()
    if not __debug__:
        raise RuntimeError('Turn on assertions')
    import sage.version
    print('SageMath',sage.version.version,flush=True)
    jobs=[]
    if args.only!='toric':
        for p in sorted((HERE/'data').glob('BRANDT_*.json')):
            obj=load(p)
            jobs.append((p,['brandt_types.py',str(obj['r']),obj['label']]))
    if args.only!='brandt':
        for d in (53,353,389):
            jobs.append((HERE/'data'/f's2_toric_{d}.json',['toric_map.py',str(d),'1:5']))
    if len(jobs)!={'all':10,'brandt':7,'toric':3}[args.only]:
        raise ValueError('incomplete input set')
    differences=[]
    for ref,cmd in jobs:
        with tempfile.TemporaryDirectory() as t:
            out=Path(t)/ref.name
            subprocess.run([sys.executable,'-B',*cmd,str(out)],cwd=HERE,stdin=subprocess.DEVNULL,
                           env=dict(os.environ,PYTHONOPTIMIZE='0'),check=True)
            old,new=load(ref),load(out)
            delta=[k for k in old.keys()|new.keys() if old.get(k)!=new.get(k)]
            if delta:
                print('DIFF',ref.name,delta,flush=True)
                differences.append(ref.name)
            else:
                print('PASS',ref.name,flush=True)
    if differences:
        raise ValueError(('inspect differences in bases, ordering or values',differences))
    print('All',len(jobs),'inputs regenerated exactly.')
if __name__=='__main__':
    main()
