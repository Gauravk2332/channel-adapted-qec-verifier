"""Third check on individual counterexamples: explicit dense Kronecker
products, direct group product strings and pair-factor membership.
Independent check for the six-qubit negative control.
"""
from itertools import product
from pathlib import Path
import json
import numpy as np
from verifier import CODES, MATS, BinaryCode, encode, decode, e1, e2, weight

# Independent phase-free single-qubit product table.
letters="IXYZ"
table={
'I':dict(zip(letters,letters)),
'X':dict(zip(letters,"XIZY")),
'Y':dict(zip(letters,"YZIX")),
'Z':dict(zip(letters,"ZYXI")),
}
def multiply_strings(a,b):
    return "".join(table[x][y] for x,y in zip(a,b))
def dense(p):
    out=np.ones((1,1),dtype=complex)
    for c in p: out=np.kron(out,MATS[c])
    return out
def symbolic_group(gens):
    g={"I"*len(gens[0])}
    for s in gens: g |= {multiply_strings(s,t) for t in g}
    return g
def direct_pairs(n):
    basis={"I"*n}
    for q in range(n):
        for c in "XY":
            basis.add("I"*q+c+"I"*(n-q-1))
    one={multiply_strings(a,b) for a in basis for b in basis}
    two={multiply_strings(a,b) for a in one for b in one}
    return one,two

def main():
    records=[]
    for name,witness in [("adapted6","IIYZII")]:
        gens=CODES[name];n=len(witness);c=BinaryCode(gens);one,two=direct_pairs(n)
        assert one=={decode(e,n) for e in e1(n)}
        assert two=={decode(e,n) for e in e2(n)}
        E=dense(witness);P=np.eye(2**n,dtype=complex)
        anti=[]
        for g in gens:
            G=dense(g)
            anti.append(bool(np.max(abs(E@G-G@E))>1e-10))
            P=P@(np.eye(2**n)+G)/2
        K=int(round(np.trace(P).real)); PE=P@E@P
        scalar=np.trace(PE)/K
        nonscalar=PE-scalar*P
        residual=float(np.linalg.norm(nonscalar,"fro"))
        groups=symbolic_group(gens)
        assert not any(anti) and witness not in groups and residual>1
        assert np.allclose(PE.conj().T,PE,atol=1e-10)
        factors=next(((a,b) for a in sorted(one) for b in sorted(one) if multiply_strings(a,b)==witness),None)
        records.append({"code":name,"pauli":witness,"weight":weight(encode(witness)),"commutator_nonzero":anti,"stabilizer_membership":witness in groups,"in_E1":witness in one,"in_literal_E2":witness in two,"E1_factors_if_E2":factors,"code_dimension":K,"scalar_real":float(scalar.real),"scalar_imag":float(scalar.imag),"frobenius_residual_PEP_minus_scalar_P":residual,"classification":"logical"})
    Path("results/witnesses.json").write_text(json.dumps(records,indent=2)+"\n")
    print(json.dumps(records,indent=2))
if __name__=="__main__": main()
