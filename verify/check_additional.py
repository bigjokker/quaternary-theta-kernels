"""Additional exact tests. Use --sage in a SageMath Python process for descents."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent


def run(name, out=None, *, sage=False):
    args = [sys.executable, '-B']
    if not sage:
        args.append('-I')
    args.append(str(HERE/(name+'.py')))
    if out is not None:
        args.append(str(out))
    print('Running', name, flush=True)
    result = subprocess.run(args, cwd=HERE, stdin=subprocess.DEVNULL,
                            env=dict(os.environ, PYTHONOPTIMIZE='0'),
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            creationflags=getattr(subprocess, 'CREATE_NO_WINDOW', 0))
    if result.returncode:
        raise RuntimeError(name + '\n' + result.stdout.decode(errors='replace')[-2400:])
    print('PASS', name, flush=True)


def load(path):
    return json.loads(path.read_text(encoding='utf-8'))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sage', action='store_true', help='Run only the SageMath tests.')
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError('Run without -O')
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        if args.sage:
            run('twist19', sage=True)
            run('selmer_own', root/'selmer.json', sage=True)
            run('check_ranks', root/'ranks.json', sage=True)
            a, b = load(root/'selmer.json'), load(root/'ranks.json')
            if set(a) != set(b) or set(a) != {f'E{i}' for i in range(1,7)}:
                raise ValueError('Curve labels differ')
            for key in sorted(a):
                v, w = a[key], b[key]
                if (v['d'] != w['base_field_discriminant'] or v['r'] != w['conductor_generator']
                        or not v['points_independent_in_Sel'] or not v['two_torsion_trivial']
                        or v['selmer_dim'] != 2 or w['selmer_2_rank'] != 2 or w['unconditional_rank'] != 2):
                    raise ValueError(key)
            print('Both descent calculations agree for all six curves.', flush=True)
            run('sage_inputs', sage=True)
        else:
            for test in ('check_orbit', 'check_composite', 'check_phases'):
                run(test)
            run('reduce_curves', root/'reductions.json')
            if load(root/'reductions.json') != load(HERE/'evidence/reductions.json'):
                raise ValueError('Reduction data differ from recorded evidence.')
            run('check_ideals')
            run('eigenlines')
    print('All additional checks passed.')


if __name__ == '__main__':
    main()
