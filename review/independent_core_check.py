"""Independent release-gate check written by Claude on 26 Dec 2026 without importing this package: dense-matrix classification of every row of per_error.csv,
from the paper definitions. Run: python -I review/independent_core_check.py results/per_error.csv"""
import numpy as np, itertools, csv, sys, functools
M={'I':np.eye(2),'X':np.array([[0,1],[1,0]]),'Y':np.array([[0,-1j],[1j,0]]),'Z':np.diag([1.,-1])}
def op(s): return functools.reduce(np.kron,[M[c] for c in s])
def pmul(a,b):  # Pauli product mod phase
    out=''
    for x,y in zip(a,b):
        if x=='I': out+=y
        elif y=='I' or x==y: out+= x if y=='I' else 'I'
        else: out+=({'X','Y','Z'}-{x,y}).pop()
    return out
def sympl(s):
    return np.array([c in 'XY' for c in s]+[c in 'YZ' for c in s],int)
def comm(a,b):
    n=len(a); x=sympl(a); y=sympl(b); return (x[:n]@y[n:]+x[n:]@y[:n])%2==0
def rank2(rows):
    A=np.array(rows)%2; r=0
    for c in range(A.shape[1]):
        p=[i for i in range(r,len(A)) if A[i,c]]
        if not p: continue
        A[[r,p[0]]]=A[[p[0],r]]
        for i in range(len(A)):
            if i!=r and A[i,c]: A[i]^=A[r]
        r+=1
    return r
codes={'perfect5':['XZZXI','IXZZX','XIXZZ','ZXIXZ'],'adapted6':['XXIIZZ','XZIZIX','ZIYZYZ','IIZXIZ']}
out={}
for name,g in codes.items():
    n=len(g[0]); assert all(comm(a,b) for a in g for b in g); r=rank2([sympl(s) for s in g]); k=n-r
    stab={'I'*n}
    for s in g: stab|={pmul(t,s) for t in stab}
    P=functools.reduce(lambda A,s:A@(np.eye(2**n)+op(s))/2,g,np.eye(2**n))
    K=round(np.trace(P).real)
    allp=[''.join(t) for t in itertools.product('IXYZ',repeat=n)]
    logical=[p for p in allp if all(comm(p,s) for s in g) and p not in stab]
    d=min(sum(c!='I' for c in p) for p in logical)
    single=['I'*n]+[('I'*i+c+'I'*(n-i-1)) for i in range(n) for c in 'XY']
    E1=sorted({pmul(a,b) for a in single for b in single})
    w2=[p for p in allp if sum(c!='I' for c in p)<=2]
    def cls(p):
        A=op(p); C=P@A@P; c=np.trace(C)/K; res=np.linalg.norm(C-c*P)
        return ('logical' if res>1e-9 else ('orthogonal' if abs(c)<1e-9 else 'scalar')), res
    sets={'E1':E1,'all_weight_le_2':w2}
    if name=='adapted6': sets['all_paulis']=allp
    for sname,ops in sets.items():
        for p in ops: out[(name,sname,p)]=cls(p)[0]
    print(name,'n',n,'rank',r,'k',k,'K',K,'stabilizer',len(stab),'logicals',len(logical),'distance',d,'|E1|',len(E1),'|w<=2|',len(w2))
    print('  undetected weight<=2:',sorted(p for p in w2 if out[(name,'all_weight_le_2',p)]=='logical'))
rows=list(csv.DictReader(open(sys.argv[1])))
cols=list(rows[0].keys()); print('columns',cols)
mism=0
for r in rows:
    key=(r['code'],r['error_set'],r[cols[3]])
    mine=out[key]
    if mine!=r[cols[5]] or mine!=r[cols[6]]: mism+=1; print('MISMATCH',r)
print('rows',len(rows),'checked',len(out),'mismatches',mism, 'all keys covered', len(rows)==len(out))
