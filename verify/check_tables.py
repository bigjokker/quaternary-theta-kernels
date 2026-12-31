"""Compare the printed Tables 3 and 6 with the records checked by run.py.

This is a PDF typesetting check. It needs PyMuPDF, unlike the arithmetic checks.
"""
from fractions import Fraction as F
import json
from pathlib import Path

import pymupdf as pdf

HERE = Path(__file__).resolve().parent


def cells(v, table):
    tally = f"{v['D_checked']} ({v['D_nonzero']})"
    other = v['d_divides_D']
    if table == 3:
        kappa, = v['kappa_ratios']
        expected = [v['f'].removesuffix('1'), v['T'], v['d'], v['classes'],
                    v['ee_S'], v['e3_S'], v['ve_S'], kappa, F(v['m'])/8, tally]
    else:
        expected = [v['d'], v['r'], v['f'], v['classes'], abs(F(v['m'])),
                    tally, f"{other['formula_holds']} of {other['count']}"]
    return list(map(str, expected))


def main():
    jobs = json.loads((HERE/'expected.json').read_text(encoding='utf8'))
    records = {r['id']: r['expected'] for r in jobs if 'expected' in r}
    if len(records) != 27:
        raise ValueError('Expected 27 table runs.')
    with pdf.open(HERE.parent/'reference/paper.pdf') as doc:
        names = doc.resolve_names()
        for table, first, width, n in [(3, '67a', 10, 22), (6, '5', 7, 5)]:
            page = names[f'table.{table}']['page']
            lines = doc[page].get_text().replace('\u2212', '-').splitlines()
            cap = next(i for i, line in enumerate(lines) if line.startswith(f'Table {table}:'))
            start = lines.index(first, cap)
            for i in range(start, start + width*n, width):
                row = lines[i:i+width]
                key = f'types_{row[2]}_{row[0]}' if table == 3 else f'law_{row[0]}_{row[1]}'
                expected = cells(records.pop(key), table)
                if row != expected:
                    raise ValueError((key, row, expected))
            print(f'Table {table}, page {page+1}. {n} rows, {width*n} cells agree.')
    if records:
        raise ValueError(sorted(records))


if __name__ == '__main__':
    main()
