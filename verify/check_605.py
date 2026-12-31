"""An integer-only check from the printed matrices, independent of the package.
Run with Python 3.10+ and no options. Writes counts_605.csv beside this file.
The default covers all discriminants through 2000, including nonfundamental ones.
"""
from fractions import Fraction as F
from itertools import combinations
from math import gcd, isqrt, lcm, prod
from pathlib import Path
import csv

CAP = 2000
# Table 4 and the two Gross forms of Example 10.1 (twice the ternary forms).
G = [
    [[10,5,0,0],[5,8,0,0],[0,0,2,1],[0,0,1,6]],
    [[2,1,0,0],[1,6,0,0],[0,0,2,1],[0,0,1,28]],
    [[4,-1,1,1],[-1,4,1,1],[1,1,8,-3],[1,1,-3,8]],
    [[2,-1,1,-1],[-1,2,0,1],[1,0,8,-4],[-1,1,-4,30]]]
T = [[[8,0,4],[0,22,0],[4,0,24]],[[6,-2,-2],[-2,30,-14],[-2,-14,30]]]
V = [2,2,-3,-3]
A2 = [[1,2,2,0],[2,1,0,2],[3,0,2,0],[0,3,0,2]]

def expect(condition, message):
    if not condition:
        raise ValueError(message)

def decompose(g):
    # Exact upper triangular completion of squares: g = U^t diag(d) U.
    n = len(g)
    u = [[F(i == j) for j in range(n)] for i in range(n)]
    d = []
    for i in range(n):
        for j in range(i,n):
            t = g[i][j]-sum(d[k]*u[k][i]*u[k][j] for k in range(i))
            if i == j:
                expect(t > 0,'nonpositive pivot')
                d.append(F(t))
            else:
                u[i][j] = t/d[i]
    return u,d

def inside(g, cap):
    # Each row contributes an integer multiple of a square after common scaling.
    u,d = decompose(g)
    n = len(g)
    den = [lcm(*(x.denominator for x in row)) for row in u]
    coefficients = [x/m**2 for x,m in zip(d,den)]
    scale = lcm(*(c.denominator for c in coefficients))
    weights = [int(c*scale) for c in coefficients]
    tails = [[(j,int(row[j]*den[i])) for j in range(i+1,n) if row[j]]
             for i,row in enumerate(u)]
    x = [0]*n
    def visit(i,budget):
        h = sum(a*x[j] for j,a in tails[i])
        m, w = den[i],weights[i]
        limit = isqrt(budget//w)
        for v in range(-((limit+h)//m),(limit-h)//m+1):
            left = budget-w*(m*v+h)**2
            x[i] = v
            if i:
                yield from visit(i-1,left)
            else:
                yield tuple(x), cap-left//scale
    yield from visit(n-1,scale*cap)

def theta(g,top):
    out = [0]*(top+1)
    for x,q2 in inside(g,2*top):
        expect(q2%2==0,'odd norm')
        out[q2//2]+=1
    return out

def automorphisms(g):
    n = len(g)
    choices = [[] for _ in range(n)]
    for x,q in inside(g,max(g[i][i] for i in range(n))):
        for i in range(n):
            if q==g[i][i]:
                choices[i].append(x)
    def count(images):
        i = len(images)
        if i==n:
            return 1  # same nonsingular Gram matrix forces determinant +/-1
        total = 0
        for x in choices[i]:
            if all(sum(a*b for a,b in zip(x,col))==g[i][j]
                   for j,col in enumerate(images)):
                gx = [sum(a*b for a,b in zip(x,row)) for row in g]
                total += count(images+[gx])
        return total
    return count([])

def planes(g,cap=CAP,return_primitive=False):
    # A primitive integral Pluecker vector (up to sign) specifies a saturated
    # plane. Its squared norm in the second compound is the Gram determinant.
    # In a fixed plane the number of index m subgroups is sum_{j|m} j by HNF.
    ij = list(combinations(range(4),2))
    exterior = [[g[i][k]*g[j][l]-g[i][l]*g[j][k] for k,l in ij] for i,j in ij]
    primitive = [0]*(cap+1)
    for w,D in inside(exterior,cap):
        a,b,c,d,e,f = w
        if a*f-b*e+c*d or (f or e or d or c or b or a)<=0 or gcd(*w)!=1:
            continue
        primitive[D]+=1
    counts = [0]*(cap+1)
    for m in range(1,isqrt(cap//3)+1):
        sigma = sum(j for j in range(1,m+1) if m%j==0)
        for D in range(1,cap//(m*m)+1):
            counts[D*m*m] += sigma*primitive[D]
    return (counts,primitive) if return_primitive else counts

def mobius(n):
    s = 1
    for p in range(2,n+1):
        if n%p==0:
            n//=p
            if n%p==0:
                return 0
            s = -s
    return s

def main():
    expect([prod(decompose(g)[1]) for g in G]==[605]*4,'determinants')
    au = [automorphisms(g) for g in G]
    mass = sum(F(1,a) for a in au)
    expect(au==[16,16,24,24] and mass==F(5,24),'mass')
    expect(all(sum(x*y for x,y in zip(row,V))==0 for row in A2),'A2 v')
    th = [theta(g,60) for g in G]
    expect(all(sum(F(v*t[n],a) for a,v,t in zip(au,V,th))==0 for n in range(61)),'theta relation')
    print('Aut',au,'mass',mass,'A2 v = 0, theta relation through q^60')
    n0,n2 = [theta(t,5*CAP) for t in T]
    expect(all((x-y)%2==0 for x,y in zip(n0,n2)),'half-integral coefficient')
    c = [(y-x)//2 for x,y in zip(n0,n2)]
    expect({n:c[n] for n in range(32) if c[n]}==
           {3:1,4:-1,11:-1,12:-1,15:1,16:2,20:1,23:-1,27:-1,31:-1},'q expansion')
    ns,primitive = zip(*(planes(g,return_primitive=True) for g in G))
    for D,goal in [(3,[0,0,0,1]),(4,[0,1,0,0]),(11,[1,1,0,0]),(23,[0,4,0,3]),
                   (31,[2,4,6,3]),(47,[0,6,0,6]),(15,[0,2,1,3]),(35,[0,0,0,0])]:
        expect([n[D] for n in ns]==goal,f'counts {D}')
    # The first two rows isolate columns 4 and 2, the third adds column 1,
    # and the row for D = 31 contributes a nonzero third coordinate.
    expect(ns[2][31]==6,'four independent count rows')
    B = [sum(F(v*n[D],a) for v,a,n in zip(V,au,ns)) for D in range(CAP+1)]
    P = [sum(F(v*n[D],a) for v,a,n in zip(V,au,primitive)) for D in range(CAP+1)]
    chi = [0,1,-1,-1,1]
    # Companion article: inverse factor for saturated planes.
    def weight(m):
        return sum(mobius(a)*b*mobius(b)*(m//(a*b))*chi[(m//(a*b))%5]
                   for a in range(1,m+1) if m%a==0
                   for b in range(1,m//a+1) if m%(a*b)==0)
    def product(d):
        return F(-2 if d%11==0 else -1,8)*c[d]*c[5*d]
    rows, failures, fund = [],[],[]
    for D in range(1,CAP+1):
        if D%4 not in (0,3):
            expect(not any(n[D] for n in ns),'impossible determinant')
            continue
        # k divides the conductor iff D/k^2 is integral and still a discriminant.
        divs = [k for k in range(1,isqrt(D)+1) if D%(k*k)==0 and D//(k*k)%4 in (0,3)]
        if len(divs)==1:
            fund.append(D)
        lhs = sum(mobius(k)*k*chi[k%5]*B[D//(k*k)] for k in divs)
        rhs = F(-2 if D%11==0 else -1,8)*c[D]*c[5*D]
        pred = sum(weight(k)*product(D//(k*k)) for k in divs)
        if lhs!=rhs or P[D]!=pred:
            failures.append(D)
        rows.append([D,max(divs),*[n[D] for n in ns],B[D],c[D],c[5*D],lhs,rhs,P[D],pred])
    with Path(__file__).with_name('counts_605.csv').open('w',encoding='utf8',newline='') as out:
        writer = csv.writer(out)
        writer.writerow(['D','conductor','N0','N1','N2','N3','Bv','c(D)','c(5D)','Mobius sum','product','Saturated','Saturated prediction'])
        writer.writerows(rows)
    small = [D for D in fund if D<=400]
    bad_prime = [D for D in small if D%5==0]
    expect(len(small)==122 and len(bad_prime)==20 and [D for D in bad_prime if B[D]]==[15,115,335]
           and sum(bool(B[D]) for D in small if D%5)==46,'Computation 10.2')
    expect(B[12]+2*B[3]==F(-3,8) and c[12]==-1 and c[60]==-3,'D=12')
    print('Fundamental to 400:',len(small),', multiples of 5:',len(bad_prime),
          ', nonzero multiples of 5:',[D for D in bad_prime if B[D]])
    print('Through',CAP,':',len(fund),'fundamental (',sum(bool(B[D]) for D in fund),
          'nonzero),',len(rows)-len(fund),'nonfundamental.')
    print('Mismatches (all counts or saturated counts):',len(failures))
    expect(not failures, str(failures[:20]))

if __name__=='__main__':
    main()
