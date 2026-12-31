"""Re-evaluate the fit of Computation 6.31(4) from archived numerical inputs.
The L-values are data here, not independently determined quantities.
"""
import csv, json, math, sys
from collections import Counter
from pathlib import Path

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from check_631 import check, fundamental, sign
PAIRS=[(5,11),(5,19),(5,29),(13,17),(13,23),(17,13),(17,19)]

def run():
    groups=Counter()
    rows=[]
    data=json.loads((HERE/'data/fit.json').read_text(encoding='utf8'))
    for d,r in PAIRS:
        rec=data[f'{d}-{r}']
        check((rec['d'],rec['r'],rec['DMAX'])==(d,r,200),(d,r))
        Ds=[n for n in range(d,201,d) if n%r and fundamental(n)]
        for orbit in rec['orbits']:
            for z,e in enumerate(orbit['emb'],1):
                ad=complex(*e['ad'])
                L=complex(*e['L'])
                check(abs(L)>1e-10,'central value')
                for n in Ds:
                    label=str(n)
                    v=e['D'][label]
                    B=complex(*v['B'])
                    exact_zero=orbit['B'][label]['B']=='0'
                    check(exact_zero==(B==0),(d,r,n,'zero flag'))
                    Lt=complex(*v['Lt'])
                    chi=sign(n,r)
                    plane_count=rec['total'][label]
                    delta=1 if pow(n//d,(d-1)//2,d)==1 else -1
                    formula=(2*ad.real-delta)*ad/d/(4*r*math.sqrt(d))
                    check(abs(formula)>1e-10,(d,r,n,'fitted factor'))
                    if abs(Lt)<1e-10:
                        check(exact_zero,'numerical zero')
                        status='small twisted value'
                        y=rel=''
                    else:
                        y=B*float(e['Lad'])/(math.pi*math.sqrt(n)*(L*Lt).conjugate())
                        check(abs(y-complex(*v['Y']))<1e-13,'quotient field')
                        rel=abs(y-formula)/abs(formula)
                        status='zero count' if exact_zero else 'fit'
                    groups[chi,status]+=1
                    if chi==1:
                        check(plane_count==0 and exact_zero,(n,'local obstruction'))
                    rows.append([d,r,orbit['k'],z,n,chi,plane_count,abs(Lt),status,y,formula,rel])
    print(len(rows),'cases',dict(groups))
    errors=[x[-1] for x in rows if x[8]=='fit']
    print('Nonzero sample',len(errors),'maximum relative error',max(errors))
    print('Unrestricted discrepancies',sum(x[-1]!='' and x[-1]>1e-8 for x in rows))
    check(len(rows)==377 and len(errors)==210 and max(errors)<3.9e-12 and groups=={(-1,'fit'):210,(1,'zero count'):161,(1,'small twisted value'):4,(-1,'small twisted value'):2},'fit')
    with (HERE/'quotients_631.csv').open('w',encoding='utf8',newline='') as f:
        w=csv.writer(f)
        w.writerow(['d','r','Orbit','Pair (1-based)','D','chi_minus_D_at_r','Total planes',
                    'Twisted absolute value','Status','Numerical Y','Proposed expression','Relative error'])
        w.writerows(rows)

if __name__=='__main__':
    run()
