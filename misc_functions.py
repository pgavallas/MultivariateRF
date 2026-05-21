
from math import factorial
import numpy as np
from numpy import linalg as la



def expMattern(p,x,y,bx,by):
    r = np.sqrt( (x/bx)**2 + (y/by)**2)       
    p1 = np.exp(-np.sqrt(2*p+1)*r)
    p2 = factorial(p)/factorial(2*p)
    sump= 0
    for i in range(0,p+1):
        p3 = factorial(p+i)/(factorial(i)*factorial(p-i))
        p4 = (2*r*np.sqrt(2*p+1))**(p-i)
        sump = p3*p4 + sump
    return p1*p2*sump

def nearestPD(A):
    """Find the nearest positive-definite matrix to input
    A Python/Numpy port of John D'Errico's `nearestSPD` MATLAB code [1], which
    credits [2].
    [1] https://www.mathworks.com/matlabcentral/fileexchange/42885-nearestspd
    [2] N.J. Higham, "Computing a nearest symmetric positive semidefinite
    matrix" (1988): https://doi.org/10.1016/0024-3795(88)90223-6
    """
    if isPD(A):
        return A
    B = (A + A.T) / 2
    _, s, V = la.svd(B)
    H = np.dot(V.T, np.dot(np.diag(s), V))
    A2 = (B + H) / 2
    A3 = (A2 + A2.T) / 2
    if isPD(A3):
        return A3
    spacing = np.spacing(la.norm(A))
    I = np.eye(A.shape[0])
    k = 1
    while not isPD(A3):
        mineig = np.min(np.real(la.eigvals(A3)))
        A3 += I * (-mineig * k**2 + spacing)
        k += 1
    return A3
def isPD(B):
    """Returns true when input is positive-definite, via Cholesky"""
    try:
        _ = la.cholesky(B)
        return True
    except la.LinAlgError:
        return False
'''
if __name__ == '__main__':
    import numpy as np
    for i in range(10):
        for j in range(2, 100):
            A = np.random.randn(j, j)
            B = nearestPD(A)
            assert (isPD(B))
    print('unit test passed!')
'''
