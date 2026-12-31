"""Check the release manifest. Optional --examples compares five generated CSVs."""
from pathlib import Path
import argparse
import csv
import hashlib
import math
import re

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
EXAMPLES = {
    'counts_605': 1000, 'cases_631': 419, 'quotients_631': 377,
    'curve_checks': 18, 'period_checks': 8,
}


def check_manifest():
    seen = set()
    for line in (ROOT/'SHA256SUMS').read_text(encoding='utf-8').splitlines():
        match = re.fullmatch(r'([0-9a-f]{64})  ([^\\]+)', line)
        if not match:
            raise ValueError('Bad manifest row')
        digest, name = match.groups()
        path = (ROOT/name).resolve()
        if (path in seen or not path.is_relative_to(ROOT)
                or path.relative_to(ROOT).as_posix() != name):
            raise ValueError('Invalid manifest entry ' + name)
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError('Digest differs for ' + name)
        seen.add(path)
    if not {ROOT/'reference/paper.pdf', ROOT/'article/signed-law.pdf', HERE/'expected.json',
            HERE/'integrity.py'} <= seen:
        raise ValueError('Missing essential entries')
    print('SHA-256 verified for', len(seen), 'files.')


def csv_rows(path):
    with path.open(encoding='utf-8', newline='') as f:
        return list(csv.reader(f))


def compare_examples():
    for stem, count in EXAMPLES.items():
        filename = stem + '.csv'
        recorded = csv_rows(HERE/'evidence'/filename)
        rebuilt = csv_rows(HERE/filename)
        if len(recorded) != count + 1 or len(rebuilt) != len(recorded):
            raise ValueError(('row count', filename))
        for i, (a, b) in enumerate(zip(recorded, rebuilt), 1):
            if a == b:
                continue
            # Only the quotient test uses floating-point arithmetic.
            if stem != 'quotients_631' or i == 1 or len(a) != len(b):
                raise ValueError((filename, i))
            for j, (x, y) in enumerate(zip(a, b), 1):
                if x == y:
                    continue
                if j not in (8, 10, 11, 12) or not math.isclose(
                        float(x), float(y), rel_tol=1e-12, abs_tol=1e-14):
                    raise ValueError((filename, i, j, x, y))
        print(filename, count, 'data rows agree.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--examples', action='store_true')
    args = parser.parse_args()
    check_manifest()
    if args.examples:
        compare_examples()
