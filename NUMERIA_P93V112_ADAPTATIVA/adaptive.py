"""Exact rational reference for nested directional gain (not an Arb certificate)."""
from sympy import Matrix, eye, zeros, Rational

def require(ok, msg):
    if not ok: raise ValueError(msg)

def pd(a):
    a=Matrix(a)
    require(a.rows==a.cols and a==a.T,'symmetric square matrix required')
    return all(a[:i,:i].det()>0 for i in range(1,a.rows+1))

def gain(g,k,z,eta):
    g,k,z=map(Matrix,(g,k,z)); eta=Rational(eta)
    require(eta>0 and pd(g),'positive Gram and eta required')
    require(k.rows==g.rows==z.rows,'shape mismatch')
    if not z.cols: return zeros(k.cols)
    require(z.rank()==z.cols,'dependent directions')
    b=z.T*k
    return b.T*(z.T*g*z).inv()*b/eta

def propose(g,k,w,z=None):
    """Exact reference proposal G^-1 K w; real implementation may use dyadic approximations."""
    g,k,w=map(Matrix,(g,k,w)); require(pd(g),'Gram not positive')
    z=zeros(g.rows,0) if z is None else Matrix(z)
    for v in (g.inv()*k*w).columnspace():
        candidate=z.row_join(v)
        if candidate.rank()>z.cols: z=candidate
    return z

def restricted_residual(g,k,z,w,eta):
    g,k,z,w=map(Matrix,(g,k,z,w)); eta=Rational(eta)
    require(eta>0 and pd(g),'positive Gram and eta required')
    require(z.rank()==z.cols,'dependent directions')
    r=k*w-g*z*(z.T*g*z).inv()*z.T*k*w
    return r.T*g.inv()*r/eta
