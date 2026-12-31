"""Check Computation 6.31(5). With --ranges, count discriminants only.
Otherwise rebuild all nine genera and compare with the class number formula.
"""
import csv
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import gcd, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
PKG = HERE
NINE = [(5,11),(5,19),(17,19),(37,11),(53,11),(89,11),(13,43),(17,43),(41,37)]
EVEN = {(5,11),(5,19),(13,43),(17,43),(41,37)}
NINETEEN = [(5,11),(5,19),(5,29),(5,31),(5,41),(13,3),(13,17),(13,23),(13,29),
            (17,13),(17,19),(29,5),(29,7),(37,3),(37,7),(37,11),(41,5),(53,11),(61,3)]
ELEVEN = [(5,11),(37,11),(53,11),(269,11),(73,19),(101,19),(137,19),(149,19),(41,37),(13,17),(53,17)]

def check(ok,detail):
    if not ok:
        raise ValueError(str(detail))

def fundamental(D):
    # Strip a factor 4 exactly when the negative squarefree radicand needs it.
    if D % 4 == 3:
        n = D
    elif D % 16 in (4,8):
        n = D//4
    else:
        return False
    return all(n%(k*k) for k in range(2,isqrt(n)+1))

def sign(D,r):
    return 1 if (-D)%r in {x*x%r for x in range(1,r)} else -1

def eligible(pairs,limit,all_even):
    for d,r in pairs:
        for D in range(3,limit+1):
            if not (D%2 or D==4 or (d,r) in all_even):
                continue
            if gcd(D,d*r)==1 and fundamental(D):
                yield d,r,D

@lru_cache(None)
def h(D):
    # Proper classes of binary forms [a,b,c]. Choose b>=0 on the boundaries.
    total = 0
    for a in range(1,isqrt(D//3)+1):
        for b in range(-a+1,a+1):
            c,rem = divmod(D+b*b,4*a)
            if rem==0 and (a<c or a==c and b>=0) and gcd(a,b,c)==1:
                total+=1
    return total

def predicted(d,r,D):
    return F(h(D)*h(d*D),8*{3:6,4:4}.get(D,2)) if sign(D,r)==-1 else F(0)

def read_json(p):
    return json.loads(p.read_text(encoding='utf8'))

def rebuild(d,r):
    from lattice import genus_by_neighbours, aut_order, sublattice_counts, zeta_K_minus_one
    from law_check import seed_gram
    from law_check_types import order_gram
    g0 = (seed_gram(d,r) if r%4==3 else
          order_gram(read_json(PKG/'data/BRANDT_37b.json')['order'],d))
    classes,_ = genus_by_neighbours(g0,2)
    aut = [aut_order(g) for g in classes]
    check(sum(F(1,a) for a in aut)==F((r-1)**2,16)*zeta_K_minus_one(d),(d,r,'mass'))
    b = defaultdict(F)
    for g,a in zip(classes,aut):
        for D,n in sublattice_counts(g,200).items():
            b[D]+=F(n,a)
    return b

def main():
    cases = list(eligible(NINE,200,EVEN))
    signs = Counter(sign(D,r) for d,r,D in cases)
    print('6.31(5) distinct triples',len(cases),dict(signs))
    check(signs=={-1:215,1:204} and len(set(cases))==419,signs)
    for d,r in NINE:
        values = [sign(D,r) for a,b,D in cases if (a,b)==(d,r)]
        print((d,r),values.count(-1),values.count(1))
    for pairs,cap in [(NINETEEN,200),(ELEVEN,300)]:
        result = Counter((sign(D,r),D%2) for d,r,D in eligible(pairs,cap,pairs))
        print('Later samples',len(pairs),'genera, minus',result[-1,0]+result[-1,1],
              'of which even',result[-1,0],'plus',result[1,0]+result[1,1])
    for limits in [[6000,5000,200,200,200,200],[6000,6000,600,900,900,1200,300]]:
        values = [D for bound in limits for D in range(3,bound+1) if D%4 in (0,3)]
        print('7.169 sample',len(values),'nonfundamental',sum(not fundamental(x) for x in values))
    if '--ranges' in sys.argv:
        return
    sys.path.insert(0,str(HERE))
    rows = []
    for d,r in NINE:
        B = rebuild(d,r)
        for a,b,D in cases:
            if (a,b)!=(d,r):
                continue
            goal = predicted(d,r,D)
            check(B[D]==goal,(d,r,D,B[D],goal))
            row = [d,r,D,sign(D,r),goal,B[D]]
            rows.append(row)
    with (HERE/'cases_631.csv').open('w',encoding='utf8',newline='') as out:
        writer = csv.writer(out)
        writer.writerow(['d','r','D','chi_minus_D_at_r','Prediction','Recomputed B1'])
        writer.writerows(rows)
    print('Values match for all',len(rows),'distinct triples.')

if __name__=='__main__':
    main()
