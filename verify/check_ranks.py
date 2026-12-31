"""Rebuild the rank certificates for the six pairs of points in Table 5.
Run from a SageMath Python interpreter with assertions enabled.
"""
from pathlib import Path
import sys, json
sys.path.insert(0,str(Path(__file__).resolve().parent))
from sage.all import EllipticCurve, NumberField, QQ, pari, polygen, proof
from check_curves import read_table
from descent import nf_pol_and_var, run_unconditional_2descent
from descent_odd import check_e6
from sage.libs.eclib.interface import mwrank_EllipticCurve

HEIGHTS=['1.894769','3.629917','1.187708','0.346579','10.576550','0.504954']

def main():
    if not __debug__:
        raise RuntimeError('Rerun without -O.')
    proof.all(True)
    cache={}
    result={}
    for i,d,r,raw in read_table():
        x=polygen(QQ)
        K=NumberField(x**2-d,'w')
        def embed(z):
            return K(QQ(z.a.numerator)/z.a.denominator)+K.gen()*QQ(z.b.numerator)/z.b.denominator
        a,P,Q=([embed(v) for v in group] for group in raw)
        E=EllipticCurve(K,a)
        pts=[E(P),E(Q)]
        assert E.conductor()==K.ideal(r)
        bnf=pari.bnfinit(K.pari_polynomial(),1)
        assert int(pari.bnfcertify(bnf))==1
        name=f'E{i}'
        print('Starting',name,'conductor',r,'over discriminant',d,flush=True)
        if i==6:
            data=check_e6(K,a,tuple(P),tuple(Q))
        else:
            data=run_unconditional_2descent(name,K,bnf,*nf_pol_and_var(bnf),a,tuple(P),tuple(Q),cache)
        assert data['L_field']['bnfcertify']==1
        assert data['torsion_order']==1 and data['selmer_2_rank']==2
        hdet=E.height_pairing_matrix(pts,precision=120).determinant()
        data['determinant_rounded']=f'{float(hdet):.6f}'
        assert data['determinant_rounded']==HEIGHTS[i-1]
        if i==1:
            w=K.gen()
            R=E((-3*w-1)/2,(w+1)/2)
            assert 3*R==pts[0]
            alt=E.height_pairing_matrix([R,pts[1]],precision=120).determinant()
            assert f'{float(alt):.6f}'=='0.210530'
            data['P_is_triple']=True
            data['alternate_determinant_rounded']='0.210530'
        data['conductor_generator']=r
        data['base_field_discriminant']=d
        data['base_field_certified']=True
        result[name]=data
        print('PASS',name,'rank 2, Selmer dimension 2, height determinant',data['determinant_rounded'],flush=True)
    assert set(result)=={f'E{i}' for i in range(1,7)}
    twist=EllipticCurve('19a1').quadratic_twist(157).minimal_model()
    mw=mwrank_EllipticCurve([int(a) for a in twist.ainvs()])
    assert int(mw.rank())==int(mw.rank_bound())==int(mw.selmer_rank())==2
    print('PASS 19a1 twisted by 157 over Q, rank 2 by mwrank',flush=True)
    if len(sys.argv)>1:
        with open(sys.argv[1],'x',encoding='utf8') as f:
            json.dump(result,f,indent=2)
            f.write('\n')
    print('All six rank checks passed.',flush=True)

if __name__=='__main__':
    main()
