"""Run the five arithmetic checks that use only the Python standard library."""
from pathlib import Path
import subprocess, sys
HERE=Path(__file__).resolve().parent
def main():
    for name in ['605','631','quotients','curves','periods']:
        print('Running check_'+name+'.py',flush=True)
        subprocess.run([sys.executable,'-I','-B',str(HERE/f'check_{name}.py')],
                       cwd=HERE,stdin=subprocess.DEVNULL,check=True,
                       creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
    print('Five example checks passed.')
if __name__=='__main__':
    main()
