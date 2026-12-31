"""Check Table 5 over Q(sqrt(d)), including independent lower bounds on rank.
The coefficients and points are read from the LaTeX table. Standard library only.
No height, Selmer, conductor, modularity, rank upper bound or saturation test.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from pathlib import Path
import csv
import re
from math import isqrt

HERE = Path(__file__).resolve().parent
TEX = HERE.parent/'reference/sec8_2_curves.tex'

def require(condition,what):
    if not condition:
        raise ValueError(what)

@dataclass(frozen=True)
class Quad:
    a: F
    b: F
    d: int
    def __add__(self,z):
        return Quad(self.a+z.a,self.b+z.b,self.d)
    def __mul__(self,z):
        return Quad(self.a*z.a+self.d*self.b*z.b,self.a*z.b+self.b*z.a,self.d)
    def mod(self,p,w):
        return ((self.a.numerator*pow(self.a.denominator,-1,p))+
                (self.b.numerator*pow(self.b.denominator,-1,p))*w)%p

def read_number(term,d):
    text=term.replace(' ','').replace('\\tfrac','').replace('\\','')
    m=re.fullmatch(r'\{([^{}]+)\}(?:\{(\d+)\}|(\d+))',text)
    s,den=(m[1],int(m[2] or m[3])) if m else (text,1)
    chunks=re.findall(r'[+-]?(?:\d+w?|w)',s)
    require(''.join(chunks)==s and chunks,term)
    ab=[0,0]
    for chunk in chunks:
        v=chunk.rstrip('w')
        ab[chunk.endswith('w')]+=int(v+'1' if v in ('','-','+') else v)
    return Quad(F(ab[0],den),F(ab[1],den),d)

def read_table():
    body=TEX.read_text(encoding='utf8').split(r'\label{tab:curves}')[1].split(r'\bottomrule')[0]
    chunks=re.split(r'\$E_(\d)\$ & \$\((\d+),(\d+)\)\$',body)[1:]
    for i in range(0,len(chunks),4):
        num,d,r,block=chunks[i:i+4]
        values=[[read_number(q,int(d)) for q in line.split(',')]
                for line in re.findall(r'\\bigl\((.*?)\\bigr\)',block)]
        require(list(map(len,values))==[5,2,2],num)
        yield int(num),int(d),int(r),values

def on_curve(co,P):
    a,b,c,d,e=co
    x,y=P
    return y*y+a*x*y+c*y==x*x*x+b*x*x+d*x+e

def reduction(values,p,w):
    # Complete the square: Y = y + (a1*x+a3)/2. Count all points, and list
    # the doubles using the ordinary tangent formula. None is infinity.
    co,P,Q=[[x.mod(p,w) for x in vector] for vector in values]
    a,b,c,d,e=co
    half=pow(2,-1,p)
    A,B,C=(b+(a*half)**2)%p,(d+a*c*half)%p,(e+(c*half)**2)%p
    if (A*A*B*B-4*B**3-4*A**3*C-27*C*C+18*A*B*C)%p==0:
        return None
    sq={y*y%p:y for y in range(p)}
    order=1
    doubles={None}
    for x in range(p):
        f=(x**3+A*x*x+B*x+C)%p
        if f not in sq:
            continue
        y=sq[f]
        order+=2 if y else 1
        if y:
            slope=(3*x*x+2*A*x+B)*pow(2*y,-1,p)%p
            X=(slope**2-A-2*x)%p
            Y=(slope*(x-X)-y)%p
            doubles.update([(X,Y),(X,-Y%p)])
    outs=[]
    for x,y in [P,Q]:
        Y=(y+(a*x+c)*half)%p
        require((Y*Y-x**3-A*x*x-B*x-C)%p==0,(p,w,x,y))
        outs.append(int((x,Y) not in doubles))
    if order%4==2:
        require(2*len(doubles)==order,(order,len(doubles)))
    return (p,w,order,*outs)

def certificates(i,d,r,values):
    # The table below uses w=sqrt(d), converting (1+w)/2 in the text first.
    given={1:[(29,11,26,1,1),(31,25,30,0,1)],
           2:[(3,1,2,1,1),(11,5,10,0,1)],
           3:[(3,1,2,1,1),(11,5,14,0,1)],
           4:[(11,6,10,1,0),(31,8,30,1,1)],
           6:[(13,6,14,0,1),(113,12,98,1,0)]}
    found=[]
    for p in range(3,128,2):
        if p in (r,d) or any(p%j==0 for j in range(2,isqrt(p)+1)):
            continue
        for w in range(1,p):
            if (w*w-d)%p:
                continue
            try:
                rec=reduction(values,p,w)
            except ValueError as err:
                # Skip primes dividing denominators of the printed coordinates.
                if any(x.a.denominator%p==0 or x.b.denominator%p==0 for v in values for x in v):
                    continue
                raise err
            if rec:
                found.append(rec)
    odd=next(row for row in found if row[2]%2)
    if i in given:
        u,v=given[i]
        require(u in found and v in found,('printed reduction',i))
    else:
        choices=[x for x in found if x[2]%4==2 and any(x[3:])]
        u=choices[0]
        v=next(t for t in choices if t[3:]!=u[3:] and u[0]!=t[0])
    require((u[3]*v[4]-u[4]*v[3])%2==1,('dependence',i))
    return u,v,odd

def main():
    rows=[]
    for i,d,r,values in read_table():
        co,P,Q=values
        require(on_curve(co,P) and on_curve(co,Q),('equation',i))
        u,v,odd=certificates(i,d,r,values)
        print(f'E{i} OK. Independent rows {u}, {v}. Odd group {odd[:3]}')
        for name,rec in [('first',u),('second',v),('odd',odd)]:
            rows.append([i,d,r,name,*rec])
    require(len(rows)==18,'missing curves')
    with (HERE/'curve_checks.csv').open('w',encoding='utf8',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['Curve','d','r','Witness','p','sqrt(d) mod p','Group order','P outside doubles','Q outside doubles'])
        writer.writerows(rows)
    # An odd group at a good odd prime rules out rational 2-torsion by reduction.
    # A dependence can therefore be divided by 2 until one coefficient is odd.
    # The two independent rows in groups modulo doubles rule this out.

if __name__=='__main__':
    main()
