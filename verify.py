"""Computer-assisted certificate, not a Lean proof. Run with Python 3, NumPy, SciPy, g++.
All acceptance inequalities use outward rounded interval operations, not a tolerance test.
The floating inverse and discrete Lyapunov solver only propose certificates.
Assumes IEEE-754 binary64, round-to-nearest, gradual underflow, correctly rounded +,-,*,/,
no fast-math or fused contraction in interval primitives. No transcendental functions used in validation.
"""
from pathlib import Path
import subprocess
import numpy as np
from scipy.sparse import lil_matrix
from scipy.linalg import solve_discrete_lyapunov
ROOT=Path(__file__).resolve().parent
np.seterr(over="raise",invalid="raise",divide="raise",under="ignore")
assert np.finfo(np.float64).nmant==52 and np.nextafter(0.,1.)>0 and np.nextafter(0.,1.)*1.==np.nextafter(0.,1.)
up=lambda x:np.nextafter(x,np.inf)
dn=lambda x:np.nextafter(x,-np.inf)
# Explicit outward-rounded interval ops; intervals are pairs of arrays or scalars.
def point(x):
    a=np.asarray(x,dtype=np.float64);return a,a
def box(x,r):return dn(x-r),up(x+r)
def neg(A):return -A[1],-A[0]
def add(A,B):return dn(A[0]+B[0]),up(A[1]+B[1])
def sub(A,B):return add(A,neg(B))
def mul(A,B):
    v=np.array([A[0]*B[0],A[0]*B[1],A[1]*B[0],A[1]*B[1]])
    return dn(v.min(axis=0)),up(v.max(axis=0))
def div(A,B):
    assert np.all(B[0]>0) or np.all(B[1]<0)
    return mul(A,(dn(1/B[1]),up(1/B[0])))
def ab(A):return np.maximum(np.abs(A[0]),np.abs(A[1]))
def midpoint(A):return (A[0]+A[1])/2
def norm_inf(A):return rowsum_up(ab(A)).max()
def rowsum_up(X):
    s=np.zeros(X.shape[0]);
    for j in range(X.shape[1]):s=up(s+X[:,j])
    return s
def mm(A,B):
    assert A[0].ndim==2 and B[0].ndim==2 and A[0].shape[1]==B[0].shape[0]
    p=point(np.zeros((A[0].shape[0],B[0].shape[1])))
    for k in range(A[0].shape[1]):p=add(p,mul((A[0][:,k,None],A[1][:,k,None]),(B[0][None,k,:],B[1][None,k,:])))
    return p
# Center-radius multiplication; balanced products preserve cancellation substantially better
# than an ordinary interval matrix product. Each dot product is outward rounded explicitly.
def midrad(A):
    c=midpoint(A);r=up(np.maximum(c-A[0],A[1]-c));return c,r
def from_mr(c,r):return dn(c-r),up(c+r)
def nonneg_dot(A,B):
    assert np.all(A>=0) and np.all(B>=0)
    out=np.zeros((A.shape[0],B.shape[1]))
    for k in range(A.shape[1]):out=up(out+up(A[:,k,None]*B[None,k,:]))
    return out
def mm_mr(A,B):
    a,ar=midrad(A);b,br=midrad(B)
    c=a@b # proposal only
    exact_center=mm(point(a),point(b));err=ab(sub(exact_center,point(c)))
    rad=up(up(nonneg_dot(abs(a),br)+nonneg_dot(ar,abs(b)))+up(nonneg_dot(ar,br)+err))
    return from_mr(c,rad)
def get(A,idx):return A[0][idx],A[1][idx]
def transpose(A):return A[0].T,A[1].T
# Exact gains: angular correction coefficients a,b,ell and velocity gains n1,n2,n3.
rat=lambda a,b:div(point(a),point(b))
def field(U):
    w,x,y,z,X,Y,Z=[get(U,i) for i in range(7)]
    a,b,n1,n2,n3,ell,bx,bz=point(10),rat(1,20),point(2),rat(1,20),rat(3,20),point(5),rat(3,5),rat(-4,5)
    nx=mul(point(2),add(mul(x,z),mul(w,y)))
    ny=mul(point(2),sub(mul(y,z),mul(w,x)))
    nz=sub(point(1),mul(point(2),add(mul(x,x),mul(y,y))))
    by=add(mul(mul(point(2),bx),add(mul(x,y),mul(w,z))),mul(bz,ny))
    aa=mul(neg(a),Y);bb=mul(b,X);hh=mul(mul(neg(ell),bx),by)
    F=[mul(point(-.5),add(add(mul(aa,x),mul(bb,y)),mul(hh,z))),mul(point(.5),sub(add(mul(w,aa),mul(bb,z)),mul(hh,y))),mul(point(.5),sub(add(mul(w,bb),mul(hh,x)),mul(aa,z))),mul(point(.5),sub(add(mul(w,hh),mul(aa,y)),mul(bb,x))),sub(sub(sub(mul(bb,Z),mul(hh,Y)),nx),mul(n1,X)),sub(sub(sub(mul(hh,X),mul(aa,Z)),ny),mul(n2,Y)),sub(add(sub(mul(aa,Y),mul(bb,X)),sub(point(1),nz)),mul(n3,Z))]
    return np.array([v[0] for v in F]),np.array([v[1] for v in F])
def main():
    # Fixed binary64 centers are exact mathematical constants, not assumed solutions.
    data=np.load(ROOT/'shooting_centers.npz');nodes=data['nodes'];tau=float(data['tau']);m=len(nodes);h=8/m;r=1e-10;N=7*m+1
    assert m==256 and nodes.shape==(m,7) and h==.03125
    exe=ROOT/'interval_taylor.bin';subprocess.run(['g++','-std=c++17','-O2','-ffp-contract=off','-fno-fast-math',str(ROOT/'interval_taylor.cpp'),'-o',str(exe)],check=True)
    bits=lambda x:str(np.float64(x).view(np.uint64))
    inp=f'{m} {bits(h)} {bits(r)}\n'+'\n'.join(' '.join(bits(x) for x in np.r_[v,tau]) for v in nodes)+'\n'
    result=subprocess.run([str(exe)],input=inp,text=True,capture_output=True,check=True)
    raw=np.fromstring(result.stdout,sep=' ',dtype=np.uint64).view(np.float64).reshape(m,8,9,2);assert np.isfinite(raw).all() and np.all(raw[...,0]<=raw[...,1]);F=raw[:,:7,0,:];J=raw[:,:7,1:,:]
    print('Validated local Taylor flow and variational enclosures:',m,flush=True)
    # Build sparse interval Jacobian column structure for multiple-shooting residual H.
    cols=[[] for _ in range(N)];HL=np.empty(N);HH=np.empty(N);row=0
    def put(row,col,a):cols[col].append((row,float(a[0]),float(a[1])))
    for i in range(m):
        nxt=(i+1)%m
        for k in (range(7) if i<m-1 else [0,2,3,4,5,6]):
            for j in range(7):put(row,7*i+j,J[i,k,j])
            put(row,N-1,J[i,k,7]);put(row,7*nxt+k,(-1,-1))
            HL[row],HH[row]=sub(F[i,k],point(nodes[nxt,k]));row+=1
    assert row==N-2
    for j in range(4):put(row,j,mul(point(2),box(nodes[0,j],r)))
    norm=point(0.)
    for j in range(4):norm=add(norm,mul(point(nodes[0,j]),point(nodes[0,j])))
    HL[row],HH[row]=sub(norm,point(1.));row+=1
    put(row,2,(1,1));HL[row]=HH[row]=nodes[0,2]
    assert row==N-1
    A=np.zeros((N,N))
    for j,c in enumerate(cols):
        for i,lo,hi in c:A[i,j]=(lo+hi)/2
    R=np.linalg.inv(A);assert np.isfinite(R).all()
    # Validate preconditioned Jacobian I-R H'(box) using all sparse interval columns.
    rowbounds=np.zeros(N)
    for j,c in enumerate(cols):
        v=point(np.zeros(N))
        for i,lo,hi in c:v=add(v,mul(point(R[:,i]),(lo,hi)))
        target=np.zeros(N);target[j]=1
        rowbounds=up(rowbounds+ab(sub(point(target),v)))
    qbound=rowbounds.max()
    v=point(np.zeros(N))
    for i in range(N):v=add(v,mul(point(R[:,i]),(HL[i],HH[i])))
    eta=ab(v).max();lhs=up(eta+up(qbound*r))
    print('Contraction q <=',qbound,'eta <=',eta,'eta + q*r <=',lhs,'r =',r,flush=True)
    assert qbound<1 and lhs<r
    # Exact constraints imply a full periodic orbit: final omitted q_x must equal initial q_x
    # because both are positive and quaternion norm is preserved.
    U=box(nodes[0],r);assert U[0][1]>0
    v=point(0.)
    for j in range(8):v=add(v,mul(J[-1,1,j],(-r,r)))
    endx=add(F[-1,1],v);assert endx[0]>0
    Tbox=mul(point(8),box(tau,r));assert Tbox[0]>0
    f=field(U);assert f[0][2]>0
    print('Period enclosure:',Tbox,'final q_x lower:',endx[0],'section crossing speed lower:',f[0][2],flush=True)
    # Exact monodromy of the validated orbit (at its own period).
    def prod(l,k):
        if k-l==1:return J[l,:,:7,0],J[l,:,:7,1]
        j=(l+k)//2;return mm_mr(prod(j,k),prod(l,j))
    M=prod(0,m)
    # Section q_y=0, q_x>0 on unit quaternions; coordinates q_w,q_z,X,Y,Z.
    Wlo=np.zeros((7,5));Whi=np.zeros_like(Wlo)
    for j,i in enumerate([0,3,4,5,6]):Wlo[i,j]=Whi[i,j]=1
    for j,i in enumerate([0,3]):Wlo[1,j],Whi[1,j]=div(neg(get(U,i)),get(U,1))
    A=mm_mr(M,(Wlo,Whi));ratio=div(get(A,2),get(f,2));outer=mul((f[0][:,None],f[1][:,None]),(ratio[0][None,:],ratio[1][None,:]))
    idx=[0,3,4,5,6];P=get(sub(A,outer),idx)
    # Propose S from the midpoint; verify S>0 and S-P^T S P>0 by interval bounds.
    Pc=midpoint(P);S=solve_discrete_lyapunov(Pc.T,np.eye(5));S=(S+S.T)/2;assert np.array_equal(S,S.T)
    L=np.linalg.cholesky(S);Q=np.linalg.inv(L) # proposal only
    Scheck=mm_mr(mm_mr(point(Q),point(S)),point(Q.T))
    # ||Q S Q^T - I||_inf < 1 implies positive definiteness, and Q is nonsingular.
    s_margin=norm_inf(sub(Scheck,point(np.eye(5))))
    K=sub(point(S),mm_mr(mm_mr(transpose(P),point(S)),P))
    k_margin=norm_inf(sub(K,point(np.eye(5))))
    print('Poincare midpoint eigenvalues (diagnostic only):',np.linalg.eigvals(Pc),flush=True)
    print('||Q S Q^T - I||_inf <=',s_margin,flush=True)
    print('||S - DP^T S DP - I||_inf <=',k_margin,flush=True)
    assert s_margin<1 and k_margin<1
    print('PASS: periodic orbit exists and is transversely exponentially attracting.',flush=True)
    np.savez(ROOT/'certificate_output.npz',period=Tbox,initial_lo=U[0],initial_hi=U[1],poincare_lo=P[0],poincare_hi=P[1],S=S,qbound=qbound,eta=eta,lhs=lhs,r=r,s_margin=s_margin,k_margin=k_margin)
if __name__=='__main__':main()
