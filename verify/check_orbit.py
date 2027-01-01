"""Direct signed orbit test for (5,11). No import from the package.
Python 3.10+, standard library. Run with python -I -B check_orbit.py (assertions on).
"""
if not __debug__:
    raise RuntimeError('Run without -O')
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, isqrt

# Table 4 in the reference and p. 2 of the companion.
GRAM = [
    [[10,5,0,0],[5,8,0,0],[0,0,2,1],[0,0,1,6]],
    [[2,1,0,0],[1,6,0,0],[0,0,2,1],[0,0,1,28]],
    [[4,-1,1,1],[-1,4,1,1],[1,1,8,-3],[1,1,-3,8]],
    [[2,-1,1,-1],[-1,2,0,1],[1,0,8,-4],[-1,1,-4,30]]]
AUT = (16,16,24,24)
V = (2,2,-3,-3)
TYPES = {0:(2,-2), 2:(3,3)}    # w, e, one ideal class each
TOP = 99

def chi(a):
    return (0,1,-1,-1,1)[a % 5]

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def times(g,x):
    return tuple(dot(row,x) for row in g)

def minor(g,i,j):
    return [row[:j]+row[j+1:] for k,row in enumerate(g) if k!=i]

def det(g):
    if not g:
        return 1
    return sum((-1)**j*a*det(minor(g,0,j)) for j,a in enumerate(g[0]) if a)

def vectors(g,limit):
    # Cauchy in the positive metric, x_i^2 <= limit * (g^{-1})_ii.
    d = det(g)
    assert all(det([r[:i] for r in g[:i]])>0 for i in range(1,len(g)+1))
    bounds = [isqrt(limit*det(minor(g,i,i))//d) for i in range(len(g))]
    out = defaultdict(list)
    for x in product(*(range(-m,m+1) for m in bounds)):
        n = dot(x,times(g,x))
        if 0<n<=limit:
            out[n].append(x)
    return out

def bezout(a,b):
    if not b:
        return (1 if a>=0 else -1),0
    x,y = bezout(b,a%b)
    return y,x-a//b*y

def key(x,y):
    # Unique row Hermite form. No division by a binary automorphism order.
    a,b = next((a,b) for a,b in zip(x,y) if a or b)
    g = gcd(a,b)
    s,t = bezout(a,b)
    assert s*a+t*b == g
    u = tuple(s*i+t*j for i,j in zip(x,y))
    v = tuple((a*j-b*i)//g for i,j in zip(x,y))
    h = next(k for k,z in enumerate(v) if z)
    if v[h]<0:
        v = tuple(-z for z in v)
    q = u[h]//v[h]
    return tuple(i-q*j for i,j in zip(u,v)),v

def weight(g,xs,orientation):
    # Definition 5.1 via Lemma 5.2. The sign is fixed before counting planes.
    z = next(x for x in xs if any(i%5 for i in times(g,x)))
    gz = times(g,z)
    def local(x):
        gx = times(g,x)
        if dot(x,gx)%5 or not any(i%5 for i in gx):
            return 0
        if dot(x,gz)%5:
            return chi(dot(x,gz))
        k = next(k for k in range(1,5) if all((a-k*b)%5==0 for a,b in zip(gx,gz)))
        return chi(k)
    total = sum(map(local,xs))
    assert total and abs(total)==abs(2*orientation)
    # Corollary 5.7 and the simple zero eigenspace of A_2 imply beta ∝ V.
    # The magnitudes above leave one sign, here chosen positive at L_0.
    sign = 1 if total*orientation>0 else -1
    return lambda x: sign*local(x)

def ternary(g,z,psi):
    # Quotient by a seed generator. One coordinate of z has absolute value 1.
    gz = times(g,z)
    h = next(i for i,t in enumerate(z) if abs(t)==1)
    M = [[2*g[i][j]-a*b//5 for j,b in enumerate(gz)] for i,a in enumerate(gz)]
    assert times(M,z)==(0,)*4
    M = minor(M,h,h)
    def wt(y):
        return psi(y[:h]+(0,)+y[h:])
    return M,vectors(M,25*TOP),wt

def minors(x,y):
    return (x[i]*y[j]-x[j]*y[i] for i,j in combinations(range(4),2))

def reduced(g,vec):
    # 3a^2 <= D <= TOP, 4c <= TOP/a+a <= TOP+1.
    seen = set()
    for a in range(1,isqrt(TOP//3)+1):
        for x in vec[2*a]:
            gx = times(g,x)
            for c in range(a,(TOP+a*a)//(4*a)+1):
                for y in vec[2*c]:
                    b = dot(gx,y)
                    D = 4*a*c-b*b
                    if abs(b)>a or D>TOP:
                        continue
                    pair = key(x,y)
                    if pair in seen:
                        continue
                    seen.add(pair)
                    yield D, x,y,a,b,c

def collect():
    left,right = Counter(),Counter()
    orbit27 = Counter()
    ns,ps = [Counter() for _ in GRAM],[Counter() for _ in GRAM]
    cf,tw = Counter(),Counter()
    for i,g in enumerate(GRAM):
        assert det(g)==605
        vec = vectors(g,2*((TOP+1)//4))
        psi = weight(g,vec[10],V[i])
        seeds = [x for x in vec[10] if not any(t%5 for t in times(g,x))]
        assert len(seeds)==(2 if i in TYPES else 0)
        signed = [(times(g,x),F(psi(x),AUT[i])) for x in vec[10] if psi(x)]
        print('class',i,'#norm5',len(vec[10]),'beta',sum(map(psi,vec[10])),'seeds',seeds)
        for D,x,y,a,b,c in reduced(g,vec):
            ns[i][D] += 1
            index = gcd(*minors(x,y))
            ps[i][D] += int(index==1)
            for gz,w in signed:
                s,t = dot(gz,x),dot(gz,y)
                A = 2*c*s*s-2*b*s*t+2*a*t*t
                assert 0<=A<=10*D
                left[D,A] += w
                if D==27 and A==72:
                    orbit27[i,index] += w
        if not seeds:
            continue
        unit,e = TYPES[i]
        M,ys,w = ternary(g,seeds[0],psi)
        for n in range(1,5*TOP+1):
            cf[n] += F(e*len(ys[n]),2*unit)
            tw[n] += F(e*sum(map(w,ys[5*n])),2*unit)
        for D in range(3,TOP+1):
            for x in ys[D]:
                mx = times(M,x)
                for y in ys[25*D]:
                    c = 2*dot(mx,y)
                    assert (c+10*D)%4==0 and abs(c)<=10*D
                    right[D,c] += F(w(y),8*unit)
    print('ell_27(72) by (class,index)',sorted(orbit27.items()))
    assert sum(v for (_,j),v in orbit27.items() if j==1)==1
    assert sum(v for (_,j),v in orbit27.items() if j==3)==-1
    return left,right,ns,ps,cf,tw

def mu(k):
    return (1,1,-1,-1,0,-1)[k]  # k<=sqrt(99/3)

def divisors(D):
    return [k for k in range(1,isqrt(D//3)+1) if D%(k*k)==0 and D//(k*k)%4 in (0,3)]

def main():
    L,R,N,P,c,t = collect()
    assert c[3]==1 and t[3]==-5 and all(t[n]==-5*c[n] for n in c)
    tests = nonzero = 0
    for D in range(3,TOP+1):
        if D%4 not in (0,3):
            continue
        eps = 1+int(D%11==0)
        div = divisors(D)
        def corrected(A):
            return sum(mu(k)*k*chi(k)*L[D//(k*k),A//(k*k)] for k in div if A%(k*k)==0)
        for A in range(10*D+1):
            T = R[D,2*A-10*D]
            assert corrected(A)==(A%2==0 and (5*D-A//2)%11==0)*T, (D,A)
            assert corrected(A)+corrected(10*D-A)==eps*T, (D,A)
            tests += 1
            nonzero += bool(T)
        def mass(C,n):
            return sum(F(v*row[n],a) for v,row,a in zip(V,C,AUT))
        def prod(n):
            return -F(1+(n%11==0),8)*c[n]*c[5*n]
        B = mass(N,D)
        assert sum(L[D,A] for A in range(10*D+1))==2*B
        assert sum(mu(k)*k*chi(k)*mass(N,D//(k*k)) for k in div)==prod(D)
        assert B==sum(k*chi(k)*prod(D//(k*k)) for k in div)
        for i in range(4):
            assert N[i][D]==sum(sum(a for a in range(1,k+1) if k%a==0)*P[i][D//(k*k)] for k in div)
        if D in (3,4,11,12,15,16,27,44,75,99):
            print('D',D,'N',[r[D] for r in N],'primitive',[r[D] for r in P],
                  'c',c[D],c[5*D],'B',B,'A',prod(D),'P',mass(P,D))
        if D in (3,11,27):
            print('ell',D,[(i,str(L[D,i])) for i in range(10*D+1) if L[D,i]])
            print('R',D,[(j,str(R[D,j])) for j in range(-10*D,10*D+1) if R[D,j]])
    assert (L[3,8],L[27,72],R[27,-126])==(F(-1,4),0,F(-3,4))
    assert (tests,nonzero)==(24799,168)
    print(tests,'(D,A) checks,',nonzero,'nonzero right sides. All passed.')

if __name__=='__main__':
    main()
