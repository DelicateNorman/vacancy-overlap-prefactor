"""Exact tests of the two endpoint moments and the determinant cancellation."""
from sympy import Matrix, diag, eye, symbols, zeros


def check(ok):
    if not ok:
        raise ValueError("determinant check failed")


def value(n, filled, wrong=None):
    # First two entries are microscopic ends. Next two form the junction.
    # Remaining coordinates have no zero modes. Scale by a positive G.
    z = symbols("z")
    g = diag(*range(2,n+2))
    u = Matrix([0,0,2,3]+[0]*(n-4))
    if wrong=="one arm":
        u[3] = 0
    E = diag(1/g[0,0],int(filled)/g[1,1],0,0,*[1/(2*g[i,i]) for i in range(4,n)])
    if wrong!="absent":
        E += u*u.T/(u.T*g*u)[0]
    L = zeros(n,2)
    L[0,0],L[1,1],L[2,0],L[3,1] = 1,1,-1,-1
    if wrong=="lost column":
        L[:,1] = L[:,0]
    # Couple high modes too.
    for i in range(4,n):
        L[i,0] = i%2
        L[i,1] = i%3
    a = eye(n)-E*g
    return (a+z*E*L*L.T).det(method="berkowitz").expand(),z


def verify(n, wrong=None):
    A,z = value(n,True,wrong)
    Q,_ = value(n,False,wrong)
    check(A==0 and Q.coeff(z,2)>0 and Q==Q.coeff(z,2)*z**2)


if __name__=="__main__":
    for n in range(4,10):
        verify(n)
        for fault in ["one arm","absent","lost column"]:
            try:
                verify(n,fault)
            except ValueError:
                pass
            else:
                raise AssertionError("accepted wrong model")
    print("6 exact finite models passed, 18 mutations rejected")
