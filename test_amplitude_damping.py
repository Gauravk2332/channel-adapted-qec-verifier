import unittest
import numpy as np
from amplitude_damping import *
class Tests(unittest.TestCase):
    def test_tp_and_independent_apply(self):
        for n in (2,3,5,6):
            V=np.eye(2**n)[:,:2]
            for g in (0,.01,.1,1):
                K=kraus_dense(n,g)
                np.testing.assert_allclose(np.einsum("aji,ajk->ik",K.conj(),K),np.eye(2**n),atol=1e-12)
                np.testing.assert_allclose(K@V,apply_bits(n,g,V),atol=1e-12)
    def test_identity_channel(self):
        for name in ("perfect5","adapted6"):
            V=code_basis(CODES[name]); f,t,_,_,omit=run(len(CODES[name][0]),0,V)
            self.assertLess(f["max_pair"],1e-12);self.assertLess(t["max_pair"],1e-12);self.assertLess(omit,1e-12)
    def test_nonzero_actual_channel(self):
        V=code_basis(CODES["adapted6"]);f,t,_,_,omit=run(6,.1,V)
        self.assertGreater(f["max_pair"],1e-6);self.assertGreater(t["max_pair"],1e-6);self.assertGreater(omit,0)
        self.assertGreaterEqual(f["max_pair"],t["max_pair"])
    def test_basis_invariance(self):
        V=code_basis(CODES["adapted6"])
        Q=np.linalg.qr(np.arange(1,17).reshape(4,4)+1j*np.eye(4))[0]
        f,*_=run(6,.05,V);f2,*_=run(6,.05,V@Q)
        np.testing.assert_allclose([f["max_pair"],f["aggregate"]],[f2["max_pair"],f2["aggregate"]],atol=1e-12)
    def test_known_unencoded(self):
        K=kraus_dense(1,.2);r=residuals(K)
        self.assertGreater(r["max_pair"],.1)
if __name__=="__main__":unittest.main()
