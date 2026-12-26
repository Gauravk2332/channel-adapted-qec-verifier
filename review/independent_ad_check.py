"""Independent amplitude-damping KL check written by Claude on 26 Dec 2026 without importing this package.
Run: python -I review/independent_ad_check.py out.json."""
import numpy as np, itertools, json, sys
P={'I':np.eye(2),'X':np.array([[0,1],[1,0]]),'Y':np.array([[0,-1j],[1j,0]]),'Z':np.diag([1.,-1])}
def op(s):
    M=np.array([[1.+0j]])
    for c in s: M=np.kron(M,P[c])
    return M
def basis(gens):
    n=len(gens[0]); Pr=np.eye(2**n,dtype=complex)
    for g in gens: Pr=Pr@(np.eye(2**n)+op(g))/2
    w,v=np.linalg.eigh((Pr+Pr.conj().T)/2); V=v[:,w>0.5]
    assert np.allclose(Pr@Pr,Pr); return V
def kraus(n,g,maxjumps=None):
    A=[np.diag([1,np.sqrt(1-g)]),np.array([[0,np.sqrt(g)],[0,0]])]
    out=[]
    for bits in itertools.product([0,1],repeat=n):
        if maxjumps is not None and sum(bits)>maxjumps: continue
        M=np.array([[1.]])
        for b in bits: M=np.kron(M,A[b])
        out.append(M)
    return out
def kl(V,Ks):
    k=V.shape[1]; AV=[K@V for K in Ks]; mx=0; tot=0
    for a in AV:
        for b in AV:
            C=a.conj().T@b; R=C-np.trace(C)/k*np.eye(k); r=np.linalg.norm(R)**2/k
            mx=max(mx,r); tot+=r
    return np.sqrt(mx),np.sqrt(tot)
codes={'perfect5':['XZZXI','IXZZX','XIXZZ','ZXIXZ'],'adapted6':['XXIIZZ','XZIZIX','ZIYZYZ','IIZXIZ']}
rows=[]
for name,g in codes.items():
    n=len(g[0]); V=basis(g)
    for gam in [0,1e-4,1e-3,1e-2,5e-2,0.1,0.2]:
        Kf=kraus(n,gam); Kt=kraus(n,gam,1)
        tp=np.abs(sum(K.T@K for K in Kf)-np.eye(2**n)).max()
        fm,fa=kl(V,Kf); tm,ta=kl(V,Kt)
        inc=sum(V.conj().T@K.T@K@V for K in Kt); om=np.linalg.norm(np.eye(V.shape[1])-inc,2)
        rows.append(dict(code=name,gamma=gam,K=V.shape[1],full_max=fm,full_agg=fa,trunc_max=tm,trunc_agg=ta,omitted=om,tp=tp))
        print(name,gam,f"full {fm:.9g} agg {fa:.9g} trunc {tm:.9g} tagg {ta:.9g} omit {om:.9g} tp {tp:.1e}")
json.dump(rows,open(sys.argv[1],'w'),indent=1)
