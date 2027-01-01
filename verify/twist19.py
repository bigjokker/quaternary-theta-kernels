"""Check the quadratic twist in Computation 10.5."""
if not __debug__:
    raise RuntimeError('Run without -O')
from sage.all import EllipticCurve, kronecker, primes, pari
from sage.libs.eclib.interface import mwrank_EllipticCurve
E = EllipticCurve('19a1'); Et = E.quadratic_twist(157).minimal_model()
print(ascii(str(Et.ainvs())), 'conductor', Et.conductor())
mw = mwrank_EllipticCurve([int(a) for a in Et.ainvs()])
print('mwrank rank', mw.rank(), 'bound', mw.rank_bound(), 'selmer', mw.selmer_rank(), 'certain', mw.certain())
er = pari.ellrank(pari.ellinit(list(Et.ainvs())))
print(ascii('ellrank ' + str(er[:3])))
print('torsion', Et.torsion_order())
ok = all(Et.ap(p) == kronecker(157, p) * E.ap(p) for p in primes(3, 200) if p not in (19, 157))
print('ap twist relation p<200:', ok)

assert ok and mw.certain() and int(mw.rank()) == int(mw.rank_bound()) == int(mw.selmer_rank()) == 2
assert int(er[0]) == int(er[1]) == 2 and Et.torsion_order() == 1
