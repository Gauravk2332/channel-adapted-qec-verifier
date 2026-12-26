"""Generate reproducible CSV evidence and JSON summary; no randomness."""
import argparse, csv, json, platform, sys
from pathlib import Path
from collections import Counter
import numpy as np
from verifier import CODES, BinaryCode, e1, e2, paulis_at_most, decode, code_basis, classify_matrix, weight, relabel_error, transform_basis, encode

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--out",type=Path,default=Path("results"))
    args=p.parse_args(); args.out.mkdir(parents=True,exist_ok=True)
    rows=[]; summary=[]
    configurations=[(name,gens,"I"*len(gens[0])) for name,gens in CODES.items()]
    for name,gens,frame in configurations:
        c=BinaryCode(gens); n=c.n; b=transform_basis(code_basis(gens),frame)
        assert b.shape[1]==2**c.k
        cases={"E1":e1(n),"all_weight_le_2":paulis_at_most(n,2)}
        if n==6: cases["all_paulis"]=paulis_at_most(n,n)
        distance,witness=c.distance(); witness=relabel_error(witness,frame)
        for label, errors in cases.items():
            count=Counter(); maxres=0.; minfail=1.; failing=[]
            for e in sorted(errors,key=lambda e:(weight(e),decode(e,n))):
                ps=decode(e,n)
                cls=c.classify(encode(relabel_error(ps,frame))); cls2,scalar,res=classify_matrix(ps,b)
                assert cls==cls2,(name,label,ps,cls,cls2,res)
                count[cls]+=1
                if cls=="logical": failing.append(ps);minfail=min(minfail,res)
                else: maxres=max(maxres,res)
                rows.append({"code":name,"frame":frame,"error_set":label,"pauli":ps,"weight":weight(e),"binary":cls,"matrix":cls2,"scalar_real":float(scalar.real),"scalar_imag":float(scalar.imag),"residual":res})
            result={"code":name,"frame":frame,"n":n,"k":c.k,"K":b.shape[1],"distance":distance,"distance_witness":witness,"error_set":label,"operators":len(errors),"orthogonal":count["orthogonal"],"scalar_including_I":count["scalar"],"logical_failures":count["logical"],"example_failure":failing[0] if failing else None,"max_detected_residual":maxres,"min_failure_residual":minfail if failing else None,"backend_disagreements":0}
            summary.append(result)
            print(name,frame,label,len(errors),dict(count), "witness",result["example_failure"],flush=True)
    with (args.out/"per_error.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    (args.out/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    with (args.out/"summary.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(summary[0]));w.writeheader();w.writerows(summary)
    (args.out/"environment.json").write_text(json.dumps({"python":platform.python_version(),"numpy":np.__version__},indent=2)+"\n")
    def row(name,frame,label):
        return next(s for s in summary if (s["code"],s["frame"],s["error_set"])==(name,frame,label))
    assert row("adapted6","IIIIII","E1")["logical_failures"]==0
    assert row("adapted6","IIIIII","all_weight_le_2")["logical_failures"]==7
    assert row("perfect5","IIIII","all_weight_le_2")["logical_failures"]==0
    print("Verified",len(rows),"case/operator comparisons")
if __name__=="__main__": main()
