import numpy as np

def lu_factorization(A):
    """
    Performs LU factorization with partial pivoting.
    Returns permutation matrix P, lower triangular matrix L,
    and upper triangular matrix U such that PA = LU.
    """
    n_rows, n_cols = A.shape
    if n_rows != n_cols:
        raise ValueError("Matrix must be square")
    U = A.copy().astype(float)
    L = np.eye(n_rows)
    P = np.eye(n_rows)
    for j in range(n_cols):
        pivot = 0
        prow = j
        for i in range(j,n_rows):
            if abs(U[i,j]) > pivot:
                pivot = abs(U[i,j])
                prow = i
        if pivot == 0:
            raise ValueError ("Matrix is singular")
        U[[j,prow],:] = U[[prow,j],:]
        P[[j,prow],:] = P[[prow,j],:]
        L[[j, prow], :j] = L[[prow,j], :j]
        for k in range(j+1,n_rows):
            L[k,j] = (U[k,j]/U[j,j])
            U[k,:] = U[k,:] - L[k,j]*U[j,:]
    return P, L, U

def forward_substitution(L, b):
    """
    Solves the lower triangular system Ly = b using forward substitution.
    Returns the solution vector y.
    """
    n = L.shape[0]
    y = np.zeros(n)
    for i in range(n):
        y[i] = b[i] - np.dot(L[i,:i],y[:i])
    return y

def backward_substitution(U, y):
    """
    Solves the upper triangular system Ux = y using backward substitution.
    Returns the solution vector x.
    """
    n = U.shape[0]
    x = np.zeros(n)
    for i in range(n-1,-1,-1):
        x[i] = (y[i] - np.dot(U[i,i+1:n], x[i+1:n]))/U[i,i]
    return x

def lu_solve(P, L, U, b):
    """
    Solves the linear system Ax = b using LU factorization results.
    Uses PA = LU and performs forward and backward substitution.
    """
    b = P@b
    y = forward_substitution(L,b)
    x = backward_substitution(U,y)
    return x

def compute_backward_error(P, A, L, U):
    """
    Computes the relative backward error ||PA - LU|| / ||A||.
    """
    error = np.linalg.norm(P@A - L@U)/np.linalg.norm(A)
    return error

def compute_residual(A, x, b):
    """
    Computes the relative residual ||Ax - b|| / ||b||.
    """
    residual = np.linalg.norm(A@x - b)/np.linalg.norm(b)
    return residual
