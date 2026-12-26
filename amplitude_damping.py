"""Exact Kraus-family Knill–Laflamme residuals; no recovery or fidelity claim."""
from itertools import product
from pathlib import Path
import argparse,csv,json
import numpy as np
from verifier import CODES, code_basis

def kraus_dense(n,gamma):
    A0=np.diag([1,np.sqrt(1-gamma)]).astype(complex)
    A1=np.array([[0,np.sqrt(gamma)],[0,0]],complex)
    ops=[]
    for bits in product((0,1),repeat=n):
        K=np.array([[1]],complex)
        for b in bits: K=np.kron(K,A1 if b else A0)
        ops.append(K)
    return np.stack(ops)

def apply_bits(n,gamma,V):
    dim=2**n
    out=np.zeros((dim,dim,V.shape[1]),complex)
    for jump in range(dim):
        for x in range(dim):
            if jump&x!=jump: continue
            y=x^jump
            a=gamma**(jump.bit_count()/2)*(1-gamma)**(y.bit_count()/2)
            out[jump,y]+=a*V[x]
    return out

def residuals(A):
    m,d,k=A.shape
    # Independent KL compression for all ordered pairs of Kraus operators.
    C=np.einsum("ami,bmj->abij",A.conj(),A,optimize=True)
    lam=np.trace(C,axis1=-2,axis2=-1)/k
    R=C-lam[:,:,None,None]*np.eye(k)
    pair=np.linalg.norm(R,axis=(-2,-1))/np.sqrt(k)
    idx=np.unravel_index(np.argmax(pair),pair.shape)
    return dict(max_pair=float(pair[idx]),aggregate=float(np.linalg.norm(pair)),
                max_pair_indices=list(map(int,idx)),pair_count=m*m)

def run(n,gamma,V):
    Ks=kraus_dense(n,gamma)
    tp=np.max(np.abs(np.einsum("aji,ajk->ik",Ks.conj(),Ks)-np.eye(2**n)))
    A=Ks@V
    A2=apply_bits(n,gamma,V)
    delta=np.max(np.abs(A-A2))
    assert tp<1e-12 and delta<1e-12
    full=residuals(A); full2=residuals(A2)
    assert np.isclose(full["max_pair"],full2["max_pair"],atol=1e-13)
    assert np.isclose(full["aggregate"],full2["aggregate"],atol=1e-13)
    selected=[i for i in range(2**n) if i.bit_count()<=1]
    truncated=residuals(A[selected])
    included=np.einsum("ami,amj->ij",A[selected].conj(),A[selected])
    omitted=float(np.linalg.norm(np.eye(V.shape[1])-included,ord=2))
    return full,truncated,float(tp),float(delta),omitted

def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,default=Path("results"));a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    rows=[]
    for code in ("perfect5","adapted6"):
        n=len(CODES[code][0]); V=code_basis(CODES[code])
        for g in (0,0.0001,0.001,0.01,0.05,0.1,0.2):
            full,trunc,tp,delta,omit=run(n,g,V)
            row=dict(code=code,n=n,K=V.shape[1],gamma=g,kraus_count=2**n,pairs=full["pair_count"],
                full_max_pair_residual=full["max_pair"],full_aggregate_residual=full["aggregate"],
                truncated_max_pair_residual=trunc["max_pair"],truncated_aggregate_residual=trunc["aggregate"],
                truncated_pairs=trunc["pair_count"],omitted_weight_operator_norm=omit,
                trace_preservation_max_abs_error=tp,dense_vs_bit_max_abs_error=delta)
            rows.append(row)
            print(code,g,"full",full["max_pair"],"truncated",trunc["max_pair"],"omitted",omit)
    with (a.out/"amplitude_damping.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    (a.out/"amplitude_damping.json").write_text(json.dumps(rows,indent=2)+"\n")
if __name__=="__main__":main()
