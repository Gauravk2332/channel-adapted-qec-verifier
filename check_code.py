"""CLI: check user-supplied commuting independent positive Pauli generators."""
import argparse,json
from collections import Counter
from verifier import *
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--generators",nargs="+",required=True)
    p.add_argument("--set",choices=["E1","E2","weight1-correction","weight2-detection"],required=True)
    p.add_argument("--frame",help="One I/H/R per qubit, code transformed relative to fixed noise.")
    a=p.parse_args()
    try: c=BinaryCode(tuple(a.generators))
    except ValueError as err: p.error(f"invalid generators: {err}")
    n=c.n
    if not 2<=n<=9:p.error("supported n: 2 through 9")
    frame=a.frame or "I"*n
    if len(frame)!=n or any(f not in "IHR" for f in frame):
        p.error(f"--frame needs exactly {n} letters from I, H, R (one per qubit)")
    b=transform_basis(code_basis(c.generators),frame)
    errors={"E1":e1,"E2":e2,"weight1-correction":lambda n:pair_products(paulis_at_most(n,1)),"weight2-detection":lambda n:paulis_at_most(n,2)}[a.set](n)
    counts=Counter(); failures=[]; disagreements=[]
    for e in sorted(errors):
        s=decode(e,n); k=c.classify(encode(relabel_error(s,frame)))
        if k!=classify_matrix(s,b)[0]: disagreements.append(s)
        counts[k]+=1
        if k=="logical":failures.append(s)
    d,w=c.distance()
    print(json.dumps(dict(n=n,k=c.k,distance=d,witness=relabel_error(w,frame) if w else None,frame=frame,error_set=a.set,operators=len(errors),counts=dict(counts),failures=failures,backend_disagreements=len(disagreements)),indent=2))
    if disagreements: raise SystemExit(f"binary and matrix backends disagree on: {' '.join(disagreements)}")
if __name__=="__main__":main()
