"""Direct whole-chain determinant diagnostics via discrete Gaussian quadrature."""
import numpy as np
from scipy.linalg import eigh_tridiagonal, cholesky


def shell(first, count, order):
    # Uniform probability on count sites first+2*j. Jacobi coefficients
    # are those of the discrete Chebyshev polynomials on consecutive nodes.
    if count <= order:
        return first+2*np.arange(count),np.ones(count)
    j = np.arange(1,order,dtype=float)
    beta = j*np.sqrt((float(count)**2-j*j)/(4*j*j-1))
    nodes, vec = eigh_tridiagonal(np.full(order,first+count-1.),beta)
    return nodes,count*vec[0]**2


def det(d, order, num):
    def points(parity):
        pos,w = [np.arange(parity,d+1,2)],[np.ones((d-parity)//2+1)]
        for k in range(num):
            n = 1 << k
            x,v = shell(2*n-parity,n,order)
            pos.extend((-x,d+x))
            w.extend((v,v))
        return np.concatenate(pos),np.sqrt(np.concatenate(w))

    x,v = points(0)
    y,w = points(1)
    def image(j):
        return 1/(np.pi*(abs(x[:,None]-j)+abs(y-j)))
    H = (image(0)*np.sign(y)-image(d)*np.sign(y-d))*v[:,None]*w
    S = np.diag(1-.5*(x==0)+.5*(x==d))-H@H.T
    upper = cholesky(S)
    logF = 2*np.log(np.diag(upper)).sum()
    return np.sqrt(d)*np.exp(logF)


if __name__ == "__main__":
    # Test the quadrature normalization and first moments independently.
    for n in (9,32,53):
        z,v = shell(1,n,8)
        for k in range(16):
            assert abs((v @ (z/(2*n))**k) - (((np.arange(n)+.5)/n)**k).sum()) < 2e-12
    for d in (2,4,6,8,14,16,18,30,32,34,62,64,66,126,128,130,256,512,1024):
        a = det(d,7,33)
        b = det(d,11,39)
        assert abs(a-b)<2e-7
        print("d=%4d  sqrt(d)*F   %.8f  %.8f" % (d,a,b))
