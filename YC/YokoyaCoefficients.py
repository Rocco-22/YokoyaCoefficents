import numpy as np
import matplotlib.pyplot as plt
import scipy as sp


_c2pi=1/(2*np.pi)

def FSGF_polar(theta, r, rs):
    return  _c2pi*np.log(np.sqrt(r**2 + np.hypot(rs[1], rs[0])**2-2*r*np.hypot(rs[1], rs[0])*np.cos(theta-np.arctan2(rs[1], rs[0]))))

def FSGF(X,Y,rs):
    return _c2pi*np.log(np.sqrt((X-rs[0])**2 + (Y-rs[1])**2))

def dG(X,Y,rs):
    return _c2pi/((X-rs[0])**2 + (Y-rs[1])**2)*np.array([X-rs[0],Y-rs[1]])

def ReadPhi(PhiData):
    L = open(PhiData).read().splitlines()
    
    nx0,Nx,ny0,Ny = [int(x) for x in L[0].split()[0:4]]
    Nx,Ny = Nx-nx0, Ny-ny0

    ix = 2
    iy = ix + Nx + 1
    ip = iy + Ny + 1 + 6
    Phi = np.array([float(x.split()[0]) for x in L[ip:ip+(Nx+1)*(Ny+1)]]).reshape(Ny+1,Nx+1)
    return Phi

def ReadGrid(grid_file, eps_file):
    """
    Port of MakeMaterial. Returns (Xp, Yp, Metal): grid planes X[0..nx+1],
    Y[0..ny+1] and Metal[j,i] (cells 0..nx, 0..ny) of the plane iz = nz/2.
    """
    with open(grid_file) as f:
        L = f.read().splitlines()
    nx, ny, nz = (int(t) for t in L[0].split()[:3])
    p = 2
    Xp = np.array([float(L[p+i].split()[0]) for i in range(nx+2)]); p += nx+2
    Yp = np.array([float(L[p+i].split()[0]) for i in range(ny+2)]); p += ny+2
    p += nz+2                                        # z planes, not used
    Mat = np.zeros((ny+1, nx+1), int)
    for k in range(nz//2 + 1):
        for j in range(ny+1):
            i = 0
            while i <= nx:
                nrun, mat = (int(t) for t in L[p].split()[:2]); p += 1
                if i + nrun - 1 > nx:
                    raise ValueError("run exceeds row")
                if k == nz//2:
                    Mat[j, i:i+nrun] = mat
                i += nrun
    epsr = np.ones(11)
    with open(eps_file) as f:
        E = f.read().splitlines()
    for line in E[1:1+int(E[0].split()[0])]:
        t = line.split()
        epsr[int(t[0])] = float(t[1])
    return Xp, Yp, epsr[Mat] > 1e10

def NodeMasks(M):
    Mp = np.pad(M, ((1, 0), (1, 0)))
    fixed = Mp[1:, 1:] | Mp[1:, :-1] | Mp[:-1, :-1] | Mp[:-1, 1:]
    fixed[:, -1] = True
    fixed[-1, :] = True
    Fp = np.pad(fixed, 1, constant_values=True)
    deep = fixed & Fp[1:-1, 2:] & Fp[1:-1, :-2] & Fp[2:, 1:-1] & Fp[:-2, 1:-1]
    deep[:, -1] = True
    deep[-1, :] = True

    p = np.pad(deep,1,constant_values=False)
    near = np.zeros_like(deep, dtype=bool)
    near = (p[2:, 1:-1] | p[:-2, 1:-1] | p[1:-1, 2:] | p[1:-1, :-2] |    
            p[2:, 2:]   | p[2:, :-2]   | p[:-2, 2:]  | p[:-2, :-2]) & ~deep
    return fixed, deep, near 

def _diff(P, dp, h, axis):
    lo = np.zeros_like(dp)
    hi = np.zeros_like(dp)
    if axis == 1:
        lo[:, 1:] = ~dp[:, :-1]
        hi[:, :-1] = ~dp[:, 1:]
    else:
        lo[1:, :] = ~dp[:-1, :]
        hi[:-1, :] = ~dp[1:, :]
    Pp = np.roll(P, -1, axis=axis)
    Pm = np.roll(P, 1, axis=axis)
    d = np.where(lo & hi, (Pp - Pm) / (2*h),
        np.where(hi, (Pp - P) / h,
        np.where(lo, (P - Pm) / h, 0.0)))
    d[dp] = 0.0
    return d
 
def gradient(Phi, deep, h):

    """One-sided/central differences that never use a deep-metal node."""
    return _diff(Phi, deep, h, 1), _diff(Phi, deep, h, 0)     # dPhi/dx, dPhi/dy

def WallLoops(Metal):
    """
    Closed wall polygons of the vacuum region, as lists of node indices (i,j).
    Every loop is traversed with the vacuum on the LEFT: the outer wall runs
    counter-clockwise, holes clockwise.
    """
    ny, nx = Metal.shape
    nxt = {}
    def add(a, b):
        if a in nxt:
            raise ValueError(f"pinch point at node {a}: two wall edges leave it")
        nxt[a] = b
    def metal(i, j):
        return 0 <= i < nx and 0 <= j < ny and Metal[j, i]
    for j in range(ny):
        for i in range(nx):
            if Metal[j, i]:
                continue
            if metal(i+1, j): add((j,i+1),  (j+1,i+1))   # metal east: go north
            if metal(i, j+1): add((j+1,i+1),(j+1,i))   # metal north: go west
            if metal(i-1, j): add((j+1,i),  (j,i))     # metal west: go south
            if metal(i, j-1): add((j,i),    (j,i+1))     # metal south: go east
    loops, seen = [], set()
    for start in list(nxt):
        if start in seen:
            continue
        loop, a = [], start
        while a not in seen:
            seen.add(a)
            loop.append(a)
            a = nxt[a]
        loops.append(np.array(loop))
    return loops

def ContourField(X,Y,m):
    Y20p = np.roll(Y,-m);Y20m = np.roll(Y,m)
    X20p = np.roll(X,-m);X20m= np.roll(X,m)
    dX = 0.5*(X20p-X20m); dY = 0.5*(Y20p-Y20m)
    dS = np.hypot(dX,dY)

    tx,ty = dX/dS, dY/dS


    Yp = np.roll(Y,-1)
    Xp = np.roll(X,-1)
    
    ds = np.abs((Xp-X)*tx+(Yp-Y)*ty)

    return ty,-tx,ds

def NormalDerivative(phi, deep, x, y, x_s, y_s, nx, ny, rs,
                     depths=range(3, 9), abscissa='nominal', samples=False):
    """
    D_k = dG_D/dn at the wall nodes, extrapolated from inside the vacuum
    (notes/derivada-normal.md). G_D = g_s + phi1.

    phi, deep : PhiData [j, i] and the deep-metal mask (NodeMasks).
    x, y      : node coordinates (Xp[:-1], Yp[:-1]); uniform step h.
    x_s, y_s  : wall node coordinates; nx, ny: outward normal (ContourField).
    rs        : source position (xs, ys) in meters.
    depths    : sampling depths in units of h, p = r_k - j*h*n_k.
    abscissa  : 'nominal' fits D against j*h;
                'real' fits against the true depth of the snapped node,
                d = (r_k - r_node) . n_k.
    samples   : if True also return (Dj, d), both of shape (K, J).

    Returns D (K,), the value of the straight-line fit at d = 0.
    """
    h = x[1] - x[0]
    dpx, dpy = gradient(phi, deep, h)

    j = np.asarray(depths, float)[None, :]               # (1, J)
    nxk, nyk = nx[:, None], ny[:, None]                  # (K, 1)
    px = x_s[:, None] - j*h*nxk                          # (K, J)
    py = y_s[:, None] - j*h*nyk

    ii = np.rint((px - x[0])/h).astype(int)
    jj = np.rint((py - y[0])/h).astype(int)
    if (ii.min() < 0 or jj.min() < 0 or
            ii.max() >= len(x) or jj.max() >= len(y)):
        raise ValueError("sampling point outside the grid")
    if np.any(deep[jj, ii]):
        raise ValueError("sampling point in deep metal: reduce depths")

    xn, yn = x[ii], y[jj]
    dgx, dgy = dG(xn, yn, rs)                            # = -grad g_s
    Dj = nxk*(dpx[jj, ii] - dgx) + nyk*(dpy[jj, ii] - dgy)

    if abscissa == 'nominal':
        d = np.broadcast_to(j*h, Dj.shape)
    elif abscissa == 'real':
        d = (x_s[:, None] - xn)*nxk + (y_s[:, None] - yn)*nyk
    else:
        raise ValueError("abscissa must be 'nominal' or 'real'")

    # least squares D = A + B d, row by row; D_k = A
    dm = d.mean(axis=1, keepdims=True)
    Dm = Dj.mean(axis=1, keepdims=True)
    B = ((d - dm)*(Dj - Dm)).sum(axis=1) / ((d - dm)**2).sum(axis=1)
    D = Dm[:, 0] - B*dm[:, 0]

    if samples:
        return D, Dj, d
    return D

    


