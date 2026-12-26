"""Deterministic reproduction of stabilizer-code detection properties.
Pauli strings use leftmost qubit 1, + Hermitian representatives, global
phase ignored in binary tests only. Matrix backend independently applies
single-qubit matrices to a tensor product basis.
"""
from __future__ import annotations
from itertools import combinations, product
from dataclasses import dataclass
from collections import Counter
from functools import lru_cache
import numpy as np

MATS = {
    "I": np.eye(2, dtype=complex),
    "X": np.array([[0,1],[1,0]], dtype=complex),
    "Y": np.array([[0,-1j],[1j,0]], dtype=complex),
    "Z": np.diag([1,-1]).astype(complex),
}
# Jackson, Grassl & Zeng (2016), arXiv:1601.05763v1, IV.A.
# Signs + as displayed in the paper.
CODES = {
    "perfect5": ("XZZXI", "IXZZX", "XIXZZ", "ZXIXZ"),
    "adapted6": ("XXIIZZ", "XZIZIX", "ZIYZYZ", "IIZXIZ"),

}

def encode(p: str) -> tuple[int,int]:
    if not p or any(c not in MATS for c in p): raise ValueError(p)
    x=z=0
    for c in p:
        x=(x<<1) | int(c in "XY")
        z=(z<<1) | int(c in "YZ")
    return x,z

def decode(e: tuple[int,int], n: int) -> str:
    x,z=e
    return "".join("IXZY"[((x>>i)&1)+2*((z>>i)&1)] for i in reversed(range(n)))

def multiply(a,b): return a[0]^b[0], a[1]^b[1]

def anticommutes(a,b):
    return ((a[0]&b[1]).bit_count()+(a[1]&b[0]).bit_count())%2

def weight(e): return (e[0]|e[1]).bit_count()

def paulis_at_most(n, max_weight, alphabet="XYZ"):
    if not (0 <= max_weight <= n): raise ValueError("invalid weight")
    out={(0,0)}
    for w in range(1,max_weight+1):
        for sites in combinations(range(n),w):
            for letters in product(alphabet,repeat=w):
                p=["I"]*n
                for i,c in zip(sites,letters): p[i]=c
                out.add(encode("".join(p)))
    return out

def pair_products(errors):
    return {multiply(a,b) for a in errors for b in errors}

def e1(n):
    """Eq. (8): pairwise products of I, X_i, Y_i, phase ignored."""
    return pair_products(paulis_at_most(n,1,"XY"))

def e2(n):
    """Eq. (9): products of elements of E1, phase ignored."""
    return pair_products(e1(n))

@dataclass
class BinaryCode:
    generators: tuple[str,...]
    def __post_init__(self):
        if not self.generators: raise ValueError("at least one generator required")
        self.n=len(self.generators[0])
        if not all(len(s)==self.n for s in self.generators): raise ValueError("length mismatch")
        self.g=tuple(map(encode,self.generators))
        if any(anticommutes(a,b) for a,b in combinations(self.g,2)):
            raise ValueError("noncommuting generators")
        self.stabilizer={(0,0)}
        for g in self.g:
            if g in self.stabilizer: raise ValueError("dependent generators")
            self.stabilizer |= {multiply(s,g) for s in self.stabilizer}
        self.k=self.n-len(self.g)
        if self.k < 0: raise ValueError("negative k")
    def classify(self,e):
        if any(anticommutes(e,g) for g in self.g):
            return "orthogonal"
        if e in self.stabilizer:
            return "scalar"
        return "logical"
    def distance(self):
        for w in range(1,self.n+1):
            failed=sorted((e for e in paulis_at_most(self.n,w) if weight(e)==w and self.classify(e)=="logical"))
            if failed: return w, decode(failed[0],self.n)
        return None,None

def apply_tensor(p, matrix):
    """Independent complex backend: apply literal 2x2 factors by tensor axes.
    No binary symplectic operations or bit masks used. Matrix columns may
    be different vectors, and first axis refers to leftmost qubit.
    """
    n=len(p)
    if matrix.ndim != 2 or matrix.shape[0] != 2**n: raise ValueError("shape")
    state=matrix.reshape((2,)*n+(matrix.shape[1],))
    for i,c in enumerate(p):
        if c!="I":
            state=np.moveaxis(np.tensordot(MATS[c],state,axes=(1,i)),0,i)
    return state.reshape(matrix.shape)

def code_basis(generators):
    """Project computational basis into simultaneous +1 eigenspace.
    Eigendecomposition gives an orthonormal basis and independently determines dimension."""
    n=len(generators[0])
    projector=np.eye(2**n,dtype=complex)
    for g in generators: projector=(projector+apply_tensor(g,projector))/2
    # Hermitian projector: eigendecomposition cheaper than full SVD.
    assert np.allclose(projector,projector.conj().T,atol=1e-10)
    assert np.allclose(projector@projector,projector,atol=1e-10)
    eig,v=np.linalg.eigh(projector)
    if not np.all(np.minimum(abs(eig),abs(eig-1))<1e-8): raise ValueError("invalid projector")
    basis=v[:,eig>0.5].copy()
    if not basis.shape[1]: raise ValueError("empty code")
    assert np.allclose(basis.conj().T@basis,np.eye(basis.shape[1]),atol=1e-10)
    for g in generators: assert np.allclose(apply_tensor(g,basis),basis,atol=1e-10)
    return basis

def classify_matrix(p,basis,tol=1e-9):
    compression=basis.conj().T@apply_tensor(p,basis)
    scalar=np.trace(compression)/basis.shape[1]
    residual=float(np.max(np.abs(compression-scalar*np.eye(basis.shape[1]))))
    if residual>tol: return "logical",scalar,residual
    if abs(scalar)<tol: return "orthogonal",scalar,residual
    if abs(abs(scalar)-1)>tol: raise AssertionError("nonunit stabilizer scalar")
    return "scalar",scalar,residual

# A frame changes the code relative to the FIXED channel. Global signs are
# irrelevant to the binary classification; the complex backend uses actual
# unitary conjugation, including its signs.
FRAME_MAPS = {"I": "IXYZ", "H": "IZYX", "R": "IXZY"}
FRAME_UNITARIES = {"I": MATS["I"],
                   "H": np.array([[1,1],[1,-1]],complex)/np.sqrt(2),
                   "R": (MATS["I"]-1j*MATS["X"])/np.sqrt(2)}
def relabel_error(p,frame):
    if len(p)!=len(frame) or any(f not in FRAME_MAPS for f in frame):
        raise ValueError("frame must have one I/H/R per qubit")
    return "".join(FRAME_MAPS[f]["IXYZ".index(c)] for c,f in zip(p,frame))

def transform_basis(basis,frame):
    n=len(frame)
    if basis.shape[0]!=2**n or any(f not in FRAME_UNITARIES for f in frame):
        raise ValueError("invalid frame")
    state=basis.reshape((2,)*n+(basis.shape[1],))
    for i,f in enumerate(frame):
        if f!="I":
            state=np.moveaxis(np.tensordot(FRAME_UNITARIES[f],state,axes=(1,i)),0,i)
    return state.reshape(basis.shape)
