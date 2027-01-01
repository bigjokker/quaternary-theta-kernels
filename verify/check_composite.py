"""Why Remark 7.165(4) distinguishes the two selection factors.
Only the right side is enumerated. Compare its two selection factors.
"""
if not __debug__:
    raise RuntimeError('Run without -O')
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import isqrt

# B = (-3,-5), ij=k. O has basis 1,a,j,b where a=(1+i)/2,
# t=(i+k)/3, b=(1+j+t)/2. Reduced discriminant 15/3=5.
def mul(x,y):
    a,b,c,d=x
    e,f,g,h=y
    return (a*e-3*b*f-5*c*g-15*d*h, a*f+b*e+5*(c*h-d*g),
            a*g+c*e+3*(d*f-b*h), a*h+d*e+b*g-c*f)

def coeff(x):
    u,v,w,z=x
    return (u-v-2*z,2*(v-z),w-3*z,6*z)

basis=[(1,0,0,0),(F(1,2),F(1,2),0,0),(0,0,1,0),(F(1,2),F(1,6),F(1,2),F(1,6))]
assert all(q.denominator==1 for a,b in product(basis,repeat=2) for q in coeff(mul(a,b)))
# Gross lattice i,j+t,j-t. The matrix is for N, not 2N.
M=((3,1,-1),(1,7,3),(-1,3,7))
def bil(x,y):
    return 2*sum(i*m*j for i,row in zip(x,M) for j,m in zip(y,row))

def vectors(h):
    # diagonal of M^{-1} = (2/5,1/5,1/5)
    a,b = isqrt(2*h//5), isqrt(h//5)
    for x in product(range(-a,a+1),range(-b,b+1),range(-b,b+1)):
        if bil(x,x)==2*h:
            yield x

def chi(x,p):
    return (pow(x,(p-1)//2,p)+1)%p-1

def sign(x,p):
    z = (1,0,0) if p==3 else (0,0,1)
    assert bil(z,z)%p==bil(x,x)%p==0
    if bil(z,x)%p:
        return chi(bil(z,x),p)
    return next(chi(t,p) for t in range(p) if all((a-t*b)%p==0 for a,b in zip(x,z)))

def symbol(x,p):
    s=1
    while x%p==0:
        # Remove a uniformizer 21. (21,21)_p = (-1/p).
        x//=p
        s*=chi(-21//p,p)
    return s*chi(x,p)

assert len(list(vectors(3)))==2 and not list(vectors(4))
d,r,n,D,t=21,5,11,3,60   # t=n A1
nc=2*n*d*D-4*t
assert nc%n and t%r==0
X,Y=list(vectors(n*n*D)),list(vectors(d*d*D))
tally=Counter(sign(y,3)*sign(y,7) for y in Y for x in X if bil(x,y)==nc)
# Passing from y to y/2 flips the weight at 3 and preserves the one at 7.
raw=F(sum(k*v for k,v in tally.items())*chi(2,3)*chi(2,7),8*3)
# (d,t/n)_p=(d,nt)_p
chars_t=tuple(symbol(t,p) for p in (3,7))
chars_A1=tuple(symbol(n*t,p) for p in (3,7))
print('d,r,n,D,nA1,nc', d,r,n,D,t,nc,'#X,#Y',len(X),len(Y))
print('tally at y',tally,'R using y/2',raw,'symbols at nA1',chars_t,'at A1',chars_A1)
assert (len(X),len(Y),tally,raw,chars_t,chars_A1)==(26,56,{0:12,1:12},F(-1,2),(1,1),(-1,1))
