"""Numba implementation of unchanged uploaded FHN periodic five-point Euler stencil.

Only used for the 100x100 spatial refinement; compared against original
NumPy implementation on the same initial fields and grid first.
"""
import numpy as np
from numba import njit

@njit(cache=True)
def fhn_euler_numba(a0, b0, Da, Db, alpha, beta, dt, dx, steps):
    a = a0.copy(); b = b0.copy()
    an = np.empty_like(a); bn = np.empty_like(b)
    n = a.shape[0]; m = a.shape[1]
    invdx2 = 1.0 / (dx*dx)
    for k in range(steps):
        for i in range(n):
            im = i-1 if i>0 else n-1
            ip = i+1 if i<n-1 else 0
            for j in range(m):
                jm = j-1 if j>0 else m-1
                jp = j+1 if j<m-1 else 0
                x=a[i,j]; y=b[i,j]
                la = (-4*x+a[im,j]+a[ip,j]+a[i,jm]+a[i,jp])*invdx2
                lb = (-4*y+b[im,j]+b[ip,j]+b[i,jm]+b[i,jp])*invdx2
                ra = x-x**3-y+alpha
                rb = (x-y)*beta
                an[i,j] = x + dt*(Da*la+ra)
                bn[i,j] = y + dt*(Db*lb+rb)
        a,an = an,a
        b,bn = bn,b
    return a,b

if __name__=='__main__':
    from fhn_five_run import initial, run_custom, refine_initial_periodic
    import time
    pars=(1.,30.,.05,2.)
    a0,b0=initial(50,20261121)
    for n,ics,steps in [(50,(a0,b0),3),(50,(a0,b0),100),(50,(a0,b0),1000),
                        (100,(refine_initial_periodic(a0),refine_initial_periodic(b0)),100)]:
        dx=1.0 if n==50 else 0.5
        dt=.001 if n==50 else .00025
        t=time.perf_counter(); x,y=run_custom(ics,pars,dt,dx,steps); ts=time.perf_counter()-t
        t=time.perf_counter(); xx,yy=fhn_euler_numba(*ics,*pars,dt,dx,steps); tj=time.perf_counter()-t
        print('parity',n,'steps',steps,'max_abs_err',max(np.max(np.abs(x-xx)),np.max(np.abs(y-yy))), 'source_time',round(ts,3),'numba',round(tj,3),flush=True)
