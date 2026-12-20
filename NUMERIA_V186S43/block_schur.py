"""Directed recursive Schur complements on contiguous head blocks."""
from flint import arb, arb_mat
from NUMERIA_V186S31.certify import lower


def block(M,r,c,a,b):
    return arb_mat(a,b,[M[i,j] for i in range(r,r+a) for j in range(c,c+b)])


def cholesky(M):
    n=M.nrows()
    L=arb_mat(n,n)
    for j in range(n):
        s=M[j,j]-sum((L[j,i]*L[j,i] for i in range(j)),arb(0))
        if not s>0:
            return None
        L[j,j]=s.sqrt()
        for k in range(j+1,n):
            L[k,j]=(M[k,j]-sum((L[k,i]*L[j,i] for i in range(j)),arb(0)))/L[j,j]
    return L


def forward(L,B):
    Y=arb_mat(B.nrows(),B.ncols())
    for i in range(B.nrows()):
        for j in range(B.ncols()):
            Y[i,j]=(B[i,j]-sum((L[i,k]*Y[k,j] for k in range(i)),arb(0)))/L[i,i]
    return Y


def blocks_positive(M,shift,chunk=16):
    n=M.nrows()
    A=arb_mat(M)
    for i in range(n):
        A[i,i]-=shift
    start=0
    trace=[]
    while A.nrows():
        n=A.nrows()
        k=min(n,chunk)
        L=cholesky(block(A,0,0,k,k))
        if L is None:
            return None
        trace.append({"first_coordinate":start,"size":k,
                      "min_Cholesky_diagonal_lower":lower(min(L[i,i].lower() for i in range(k)))})
        if n==k:
            short=None
        else:
            Y=forward(L,block(A,0,k,k,n-k))
            short=block(A,k,k,n-k,n-k)-Y.transpose()*Y
        start+=k
        if short is None:
            break
        A=short
    return trace


def certified_floor(M):
    good=512
    if blocks_positive(M,arb((1,-good))) is None:
        return None
    bad=-1
    while good-bad>1:
        mid=(good+bad)//2
        if blocks_positive(M,arb((1,-mid))) is None:
            bad=mid
        else:
            good=mid
    floor=arb((1,-good))
    return floor,blocks_positive(M,floor)
