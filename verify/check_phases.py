"""Exact level-23 check for the two comparisons in Remark 7.165(3)."""
if not __debug__:
    raise RuntimeError('Run without -O')
from fractions import Fraction as F
from itertools import product

# B=(-3,-23), t=(i+ij)/3, O basis 1,(1+i)/2,j,(1+j+t)/2.
p=23
def mul(x,y):
    a,b,c,d=x
    e,f,g,h=y
    return (a*e-3*b*f-p*c*g-3*p*d*h, a*f+b*e+p*(c*h-d*g),
            a*g+c*e+3*(d*f-b*h), a*h+d*e+b*g-c*f)

def coeff(x):
    u,v,w,z=x
    return (u-v-2*z,2*(v-z),w-3*z,6*z)

basis=[(1,0,0,0),(F(1,2),F(1,2),0,0),(0,0,1,0),(F(1,2),F(1,6),F(1,2),F(1,6))]
assert all(q.denominator==1 for a,b in product(basis,repeat=2) for q in coeff(mul(a,b)))

# Gross lattice xi + yj + zt, y,z of like parity.
def Q(x,y,z):
    return 3*x*x+2*x*z+8*z*z+23*y*y

def shell(n):
    # Q >= 2x^2+7z^2+23y^2, n<=39.
    return [b for b in product(range(-4,5),range(-1,2),range(-2,3))
            if (b[1]-b[2])%2==0 and Q(*b)==n]

assert len(shell(3))==2 and not shell(4)
z=(-2,-1,1)
xs=shell(39)
assert z in xs and len(xs)==6
factors=[]
for x in xs:
    t=Q(*(a+b for a,b in zip(x,z)))%13  # polarization mod 13
    if not t:
        t=next(i for i in range(1,13) if all((a-i*b)%13==0 for a,b in zip(x,z)))
    factors.append(t)
assert all(pow(t,6,13)==1 for t in factors)
print('norm 39',xs,'arguments mod 13',factors,'all squares')
# At 23 take a faithful odd character sending 5 to exp(2 pi i/22).
assert len({pow(5,i,p) for i in range(22)})==22 and pow(5,11,p)==p-1
assert pow(-3,11,p)==p-1
exponents=[i for i in range(22) if pow(5,2*i,p)==13]
print('square roots of 13 and exponents to base 5 mod 23',[(pow(5,i,p),i) for i in exponents])
assert len(exponents)==2 and all(i%11 for i in exponents)
