import unittest
from itertools import product, combinations
import numpy as np
from verifier import *
from verify_witnesses import direct_pairs, dense

class Tests(unittest.TestCase):
    def test_roundtrip(self):
        for n in [1,2,3]:
            for p in product("IXYZ",repeat=n):
                p="".join(p);self.assertEqual(decode(encode(p),n),p)
    def test_binary_commutation(self):
        for a in "IXYZ":
            for b in "IXYZ":
                A=MATS[a];B=MATS[b]
                self.assertEqual(bool(anticommutes(encode(a),encode(b))),not np.allclose(A@B,B@A))
    def test_tensor_vs_dense(self):
        for p in ("XIZ","YXY","ZZI","III"):
            v=np.arange(24).reshape(8,3).astype(complex)+1j
            np.testing.assert_allclose(apply_tensor(p,v),dense(p)@v)
    def test_invalid_generators(self):
        for g in [("XI","ZI"),("XX","XX"),("XI","X")]:
            with self.assertRaises(ValueError): BinaryCode(g)
    def test_codes(self):
        for name,gens in CODES.items():
            c=BinaryCode(gens); self.assertEqual(len(c.stabilizer),2**len(gens))
            self.assertEqual(c.k,2 if name=="adapted6" else 1)
            b=code_basis(gens);self.assertEqual(b.shape[1],2**c.k)
    def test_e1_cardinality_and_e2_independent(self):
        for n in (5,6,9):
            one,two=direct_pairs(n)
            self.assertEqual(len(one),1+3*n+4*n*(n-1)//2)
            self.assertEqual(one,{decode(e,n) for e in e1(n)})
            self.assertEqual(two,{decode(e,n) for e in e2(n)})
    def test_six_code_e1(self):
        c=BinaryCode(CODES["adapted6"]);b=code_basis(c.generators)
        self.assertEqual(len(e1(6)),79)
        for e in e1(6):
            self.assertNotEqual(c.classify(e),"logical")
            self.assertEqual(c.classify(e),classify_matrix(decode(e,6),b)[0])
    def test_six_code_negative_control(self):
        c=BinaryCode(CODES["adapted6"])
        self.assertEqual(c.distance()[0],2)
        self.assertEqual(c.classify(encode("IIYZII")),"logical")
        self.assertNotIn(encode("IIYZII"),e1(6))
    def test_perfect5(self):
        c=BinaryCode(CODES["perfect5"])
        self.assertEqual(c.distance()[0],3)
        self.assertTrue(all(c.classify(e)!="logical" for e in paulis_at_most(5,2)))
    def test_frame_maps(self):
        for frame in ("I","H","R"):
            U=FRAME_UNITARIES[frame]
            for p in "IXYZ":
                m=U.conj().T@MATS[p]@U
                q=MATS[relabel_error(p,frame)]
                self.assertTrue(np.allclose(m,q) or np.allclose(m,-q))
    def test_valid_negative_control(self):
        c=BinaryCode(CODES["adapted6"])
        errors=paulis_at_most(6,2)
        self.assertEqual(sum(c.classify(e)=="logical" for e in errors),7)
        self.assertTrue(all(c.classify(e)!="logical" for e in e1(6)))
        self.assertEqual(c.classify(encode("ZYIIII")),"logical")
    def test_cli_frames(self):
        """CLI reproduces the six-qubit result and rejects invalid input."""
        import json, subprocess, sys
        def cli(*args):
            return subprocess.run([sys.executable,"-B","check_code.py",*args],capture_output=True,text=True)
        r=cli("--generators",*CODES["adapted6"],"--set","E1")
        self.assertEqual(r.returncode,0,r.stderr)
        self.assertEqual(json.loads(r.stdout)["operators"],79)
        self.assertEqual(len(json.loads(r.stdout)["failures"]),0)
        r=cli("--generators",*CODES["adapted6"],"--set","E1","--frame","HHH")
        self.assertEqual(r.returncode,2); self.assertIn("--frame needs exactly 6",r.stderr)
        r=cli("--generators","XXIIZZ","XZIZIX","ZIYZYZ","IIZXIX","--set","E1")
        self.assertEqual(r.returncode,2); self.assertIn("invalid generators",r.stderr)
if __name__=="__main__": unittest.main()
