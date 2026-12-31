"""Recompute all rows of Tables 3 and 6 and the four-class example."""
from pathlib import Path
import argparse, concurrent.futures, json, os, subprocess, sys, tempfile
HERE=Path(__file__).resolve().parent

def test(job):
    label=job['id']
    args=[sys.executable,'-I','-B',*job['args']]
    with tempfile.TemporaryDirectory() as td:
        dst=Path(td)/'result.json'
        if 'expected' in job:
            args.extend(['--json',str(dst)])
        res=subprocess.run(args,cwd=HERE,stdin=subprocess.DEVNULL,stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT,creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
        if res.returncode or b'ALL CHECKS PASSED' not in res.stdout:
            raise RuntimeError(label+'\n'+res.stdout.decode(errors='replace')[-2200:])
        if 'expected' in job:
            got=json.loads(dst.read_text(encoding='utf8'))
            got.pop('seconds')
            if got!=job['expected']:
                keys=sorted(k for k in got.keys()|job['expected'].keys() if got.get(k)!=job['expected'].get(k))
                raise ValueError((label,'mismatch in',keys))
        print('PASS',label,flush=True)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jobs',type=int,default=1)
    parser.add_argument('--quick',action='store_true',help='Run only the worked example')
    a=parser.parse_args()
    items=json.loads((HERE/'expected.json').read_text(encoding='utf8'))
    if len(items)!=28 or len({j['id'] for j in items})!=28:
        raise ValueError('unexpected run list')
    if a.quick:
        items=[x for x in items if x['id']=='example']
    items.sort(key=lambda x:-x.get('expected',{}).get('classes',0))
    with concurrent.futures.ThreadPoolExecutor(max_workers=a.jobs) as pool:
        list(pool.map(test,items))
    print('Passed',len(items),'runs.')
if __name__=='__main__':
    main()
