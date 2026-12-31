"""Partial independent audit of Proposition 10.9 using archived representative,
eigenvector, ideal norm and class-index data. Does not rebuild the ideal map.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import gcd,prod
from pathlib import Path
import csv,json,sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from check_605 import planes,automorphisms,inside,theta,decompose,expect
from lattice import neighbours,zeta_K_minus_one
from law_check import seed_gram

EXPECTED={(53,(-2,-3,-7,-2)):(4,-8),(353,(-2,0,-4,-9)):(0,-64),
          (353,(1,-4,-2,-4)):(8,0),(389,(-2,0,1,7)):(16,-16)}

def isometry(g,h):
    # Find images in g of a basis for h. Determinants checked separately.
    choices=defaultdict(list)
    diag=[h[i][i] for i in range(4)]
    for x,n in inside(g,max(diag)):
        if n in diag:
            choices[n].append(x)
    def search(cols):
        j=len(cols)
        if j==4:
            return True
        for x in choices[diag[j]]:
            if all(sum(a*b for a,b in zip(x,y))==h[i][j] for i,y in enumerate(cols)):
                gx=[sum(a*b for a,b in zip(x,z)) for z in g]
                if search(cols+[gx]):
                    return True
        return False
    return search([])

def nullity_mod(equations,n):
    # Sparse elimination. Nullity over F_1009 bounds rational nullity from above.
    basis={}
    for row in equations:
        v={i:a%1009 for i,a in row.items() if a%1009}
        while v:
            k=min(v)
            if k not in basis:
                b=pow(v[k],-1,1009)
                basis[k]={j:a*b%1009 for j,a in v.items()}
                break
            mul=v[k]
            for j,c in basis[k].items():
                t=(v.get(j,0)-mul*c)%1009
                if t:
                    v[j]=t
                else:
                    v.pop(j,None)
    return n-len(basis)

def verify(d,rows):
    data=json.loads((HERE/f'data/s2_toric_{d}.json').read_text(encoding='utf8'))
    gs=data['classes']
    n=len(gs)
    expect(n=={53:31,353:486,389:410}[d],'h')
    expect(all(prod(decompose(g)[1])==d*121 for g in gs),'archived determinants')
    expect(len({tuple(theta(g,100)) for g in gs})==n,'distinctness')
    au=[automorphisms(g) for g in gs]
    mass=sum(F(1,a) for a in au)
    expect(mass==F(data['mass'])==F(100,16)*zeta_K_minus_one(d),'mass')
    by_sig=defaultdict(list)
    for j,g in enumerate(gs):
        by_sig[tuple(theta(g,24))].append(j)
    def match(h):
        expect(prod(decompose(h)[1])==d*121,'determinant')
        for j in by_sig[tuple(theta(h,24))]:
            if isometry(h,gs[j]):
                return j
        raise ValueError(('no match',h))
    root=match(seed_gram(d,11))
    # Reuse the package's construction of p-neighbours only. Check their
    # determinants, degrees and equivalences with exact square completion.
    cache={}
    def row(p,i):
        if (p,i) not in cache:
            r=Counter(match(h) for h in neighbours(gs[i],p))
            split=(d%8==1 if p==2 else pow(d,(p-1)//2,p)==1)
            expect(sum(r.values())==p*p+1+(2*p if split else 0),'degree')
            cache[p,i]=r
        return cache[p,i]
    known=set()
    queue=[root]
    while queue:
        i=queue.pop()
        if i not in known:
            known.add(i)
            queue.extend(row(2,i))
    expect(len(known)==n,'connectivity')
    expect(all(c*au[j]==row(2,j)[i]*au[i] for i in known for j,c in row(2,i).items()),'balance')
    counts=[planes(g,300) for g in gs]
    for label,info in data['lines'].items():
        lam=tuple(info['lambdas'])
        goal=EXPECTED[d,lam]
        v=info['values']
        expect(gcd(*v)==1 and len(v)==n and next(t for t in v if t)>0,'normalisation')
        pivot=next(i for i,x in enumerate(v) if x)
        eq=[]
        dims=[]
        for p,e in zip((2,3,5,7),lam):
            # Once the space is a line, commutation implies stability.
            # One nonzero coordinate then identifies the scalar.
            checked=range(n) if not dims or dims[-1]>1 else [pivot]
            for i in checked:
                r=dict(row(p,i))
                r[i]=r.get(i,0)-e
                expect(sum(c*v[j] for j,c in r.items())==0,('eigenvector',d,p,i))
                eq.append(r)
            dims.append(nullity_mod(eq,n) if len(checked)>1 else 1)
        expect(dims[-1]==1,'uniqueness')
        for D in range(1,301):
            expect(sum(F(x*ns[D],a) for x,ns,a in zip(v,counts,au))==0,(d,label,D))
        for m,target in zip(('1','5'),goal):
            rec=data['periods'][m]
            terms=rec['summands']
            coords=[tuple(x['ray_class']) for x in terms]
            ranges=[range(1+max(col)) for col in zip(*coords)]
            expect(len(set(coords))==len(terms) and set(coords)==set(product(*ranges)),'coordinate box')
            val=0
            for term in terms:
                sign={1:1,2:-1}[term['norm']%3]
                expect(sign==term['sign'] and 0<=term['class']<n,'summand')
                val+=sign*v[term['class']]
            expect(val==target==rec['values'][label],'period sum')
            rows.append([d,n,mass,lam,dims,m,len(terms),val,target])
        print('d',d,'h',n,'mass',mass,'eigenvalues',lam,'nullity bounds',dims,
              'Bv zero through 300, period sums',goal,flush=True)

def main():
    rows=[]
    for d in (53,353,389):
        verify(d,rows)
    with (HERE/'period_checks.csv').open('w',encoding='utf8',newline='') as f:
        out=csv.writer(f)
        out.writerow(['d','h','Mass','Eigenvalues','Nullity upper bounds','m','Terms','Recomputed','Printed'])
        out.writerows(rows)

if __name__=='__main__':
    main()
