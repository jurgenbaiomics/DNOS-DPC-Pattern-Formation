#!/usr/bin/env python3
"""Five-run, non-destructive convergence audit for the uploaded FHN solver.

Source: PDE_FHN_TuringPattern_param_V4.py; its mathematical update is reproduced
verbatim for variable dt/dx and parity-checked against the original solver.
This audit does not claim to recreate the historical unseeded 160000-job sweep.
"""
import argparse
import csv
import gzip
import hashlib
import importlib.util
import json
import platform
from pathlib import Path

import numpy as np

SOURCE = Path(__file__).with_name('PDE_FHN_TuringPattern_param_V4.py')


def original_module():
    spec = importlib.util.spec_from_file_location('fhn_source_unchanged', str(SOURCE))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def laplacian(x, dx):
    return (-4*x + np.roll(x,1,axis=0) + np.roll(x,-1,axis=0)
            + np.roll(x,1,axis=1) + np.roll(x,-1,axis=1))/(dx*dx)


def step_euler(a, b, Da, Db, alpha, beta, dt, dx):
    # Both increments are constructed from the old state, as in the source.
    da = dt * (Da*laplacian(a,dx) + a - a**3 - b + alpha)
    db = dt * (Db*laplacian(b,dx) + (a-b)*beta)
    a += da
    b += db


def initial(n, seed):
    rng = np.random.RandomState(seed)  # matches np.random.seed/normal in source
    return (rng.normal(loc=0.0, scale=0.5, size=(n,n)),
            rng.normal(loc=0.0, scale=0.5, size=(n,n)))


def refine_initial_periodic(x):
    # Periodic piecewise bilinear interpolation; same values at coarse nodes.
    n = x.shape[0]
    out = np.empty((2*n,2*n), dtype=np.float64)
    xp = np.roll(x,-1,axis=0)
    yp = np.roll(x,-1,axis=1)
    xyp = np.roll(xp,-1,axis=1)
    out[::2, ::2] = x
    out[1::2,::2] = (x+xp)*0.5
    out[::2,1::2] = (x+yp)*0.5
    out[1::2,1::2] = (x+xp+yp+xyp)*0.25
    assert np.array_equal(out[::2,::2],x)
    return out


def parity_check(src, seed, parameters):
    Da, Db, alpha, beta = parameters
    np.random.seed(seed)
    orig_a, orig_b = src.simulate_pattern(Da, Db, alpha, beta,
                                          width=10, steps=3, model='FHN')
    a,b = (x.copy() for x in initial(10,seed))
    for _ in range(3):
        step_euler(a,b,Da,Db,alpha,beta,0.001,1.0)
    err = max(float(np.max(np.abs(a-orig_a))),float(np.max(np.abs(b-orig_b))))
    if err > 2e-14:
        raise RuntimeError('Original FHN source parity failed: max abs diff='+str(err))
    return err


def run_custom(init, pars, dt, dx, steps):
    Da,Db,alpha,beta=pars
    cfl=max(Da,Db)*dt/(dx*dx)
    if min(Da,Db)<0 or cfl>0.25+1e-12:
        raise ValueError('Diffusion CFL fails or diffusion coefficient negative: '+str(cfl))
    a,b=(x.copy() for x in init)
    for _ in range(steps):
        step_euler(a,b,Da,Db,alpha,beta,dt,dx)
        if _%1000==0 and not (np.isfinite(a).all() and np.isfinite(b).all()):
            raise ArithmeticError('Nonfinite field / unstable numerics at step '+str(_))
    if not (np.isfinite(a).all() and np.isfinite(b).all()):
        raise ArithmeticError('Nonfinite field / unstable numerics')
    return a,b


def descriptor(field):
    # Declared manuscript protocol: normalise to [0,1], 512-bin occupancy,
    # gzip(level9) of quantised raw uint8 C-order bytes. This has NOT yet been
    # certified equal to the historical notebook's cached feature pipeline.
    field=np.asarray(field,dtype=np.float64)
    lo=float(field.min()); hi=float(field.max())
    span=hi-lo
    result={'min':lo,'max':hi,'span':span,'std':float(field.std())}
    if span<1e-10:
        return {**result,'dn_os':None,'dpc':None,'note':'nearly constant; no min-max amplification'}
    q=np.clip((field-lo)/span,0.0,1.0)
    bins=np.histogram(q,bins=512,range=(0.0,1.0))[0]
    byte_string=np.rint(q*255.0).astype(np.uint8).tobytes(order='C')
    return {**result,'dn_os':int(np.count_nonzero(bins)),
            'dpc':len(gzip.compress(byte_string,compresslevel=9,mtime=0))/len(byte_string),
            'note':''}


def compare(base, other):
    if base.shape!=other.shape:
        raise ValueError('Snapshots must be compared at equal grids')
    e=(other-base).ravel(); base=base.ravel()
    rmse=float(np.sqrt(np.mean(e**2)))
    ref_l2=float(np.linalg.norm(base))
    return {'rmse':rmse,'relative_l2_pct':100*float(np.linalg.norm(e))/max(ref_l2,1e-12)}


def csv_write(path,rows):
    with path.open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)


def tex_write(path,params,details,comps):
    lab={'A-B':'$A$ vs $B$ (time step)',
         'B-C':'$B$ vs $C$ (time step)',
         'C-D':'$C$ vs $D$ (space)',
         'A-E':'$A$ vs $E$ (duration)'}
    s=[r'% Audit output; confirm parameter provenance before submission',
       r'\begin{table}[t]',r'\centering',
       r'\caption{FitzHugh--Nagumo sensitivity for one selected parameter configuration. The spatial comparison restricts the fine-grid solution to common coarse nodes. Differences quantify numerical or final-time sensitivity rather than error against an exact solution.}',
       r'\begin{tabular}{lrrrr}',r'\hline',
       r'Comparison & rel. $L^2$ (\%) & RMSE & $\Delta$DNOS & $\Delta$DPC \\',r'\hline']
    for r in comps:
        if r['field']!='a': continue
        def fmt(x): return '--' if x is None else f'{x:.4g}'
        s.append(f"{lab[r['comparison']]} & {fmt(r['relative_l2_pct'])} & {fmt(r['rmse'])} & {fmt(r['delta_dnos'])} & {fmt(r['delta_dpc'])} " + r"\\")
    s += [r'\hline',r'\end{tabular}',
          r'\label{tab:fhn_convergence_audit}',r'\end{table}']
    path.write_text('\n'.join(s)+'\n',encoding='utf-8')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for x in ['Da','Db','alpha','beta']:
        p.add_argument('--'+x,required=True,type=float)
    p.add_argument('--width',default=50,type=int)
    p.add_argument('--steps',default=20000,type=int,help='Original FHN Euler step count; T=steps*0.001')
    p.add_argument('--seed',default=20261121,type=int)
    p.add_argument('--out',default='fhn_audit_results')
    a=p.parse_args()
    if a.steps%2 or a.steps<=0 or a.width<8:
        p.error('--steps must be a positive even integer and --width >= 8')
    out=Path(a.out)
    out.mkdir(parents=True,exist_ok=True)
    if not SOURCE.is_file(): raise FileNotFoundError(SOURCE)
    parameters=(a.Da,a.Db,a.alpha,a.beta)
    orig=original_module()
    parity=parity_check(orig,a.seed,parameters)
    n=a.width; base_dt=.001; T=a.steps*base_dt
    cases=[('A',n,1.0,base_dt,a.steps,'baseline'),
           ('B',n,1.0,base_dt/2,a.steps*2,'time_dt_2'),
           ('C',n,1.0,base_dt/4,a.steps*4,'time_dt_4'),
           ('D',2*n,0.5,base_dt/4,a.steps*4,'space_dx_2'),
           ('E',n,1.0,base_dt,a.steps*3//2,'duration_1p5')]
    seed_ics=initial(n,a.seed)
    refined_ics=tuple(refine_initial_periodic(x) for x in seed_ics)
    outputs={};metrics=[];plan=[]
    for name,ngrid,dx,dt,steps,kind in cases:
        cfl=max(a.Da,a.Db)*dt/(dx*dx)
        if min(a.Da,a.Db)<0 or cfl>0.25:
            raise ValueError(f'{name}: diffusion CFL={cfl} exceeds 0.25')
        print(f'{name}: {ngrid}x{ngrid}, dx={dx}, dt={dt}, steps={steps}, T={dt*steps:g}',flush=True)
        if name=='A':
            # Original source is used directly for baseline run.
            np.random.seed(a.seed)
            x,y=orig.simulate_pattern(*parameters,width=n,steps=a.steps,model='FHN')
        else:
            init=refined_ics if name=='D' else seed_ics
            x,y=run_custom(init,parameters,dt,dx,steps)
        outputs[name]=(x,y)
        np.savez_compressed(out/f'FHN_{name}.npz',a=x,b=y)
        plan.append({'run':name,'purpose':kind,'n':ngrid,'dx':dx,
                     'dt':dt,'steps':steps,'T':dt*steps,'diffusion_ratio':cfl})
        for field,z in [('a',x),('b',y)]:
            metrics.append({'run':name,'field':field,**descriptor(z)})
    desc_lookup={(r['run'],r['field']):r for r in metrics}
    comparisons=[]
    for ref,tgt,comparison in [('A','B','A-B'),('B','C','B-C'),('C','D','C-D'),('A','E','A-E')]:
        for idx,field in enumerate(('a','b')):
            x=outputs[ref][idx]
            y=outputs[tgt][idx]
            if comparison=='C-D':y=y[::2,::2]
            result=compare(x,y)
            desc_x=desc_lookup[(ref,field)]
            desc_y=descriptor(y) if comparison=='C-D' else desc_lookup[(tgt,field)]
            dx=desc_x['dpc'];dy=desc_y['dpc']
            sx=desc_x['dn_os'];sy=desc_y['dn_os']
            comparisons.append({'comparison':comparison,'field':field,
                'reference':ref,'test':tgt,**result,
                'delta_dnos':None if sx is None or sy is None else sy-sx,
                'delta_dpc':None if dx is None or dy is None else dy-dx,
                'dpc_reference':dx,'dpc_test':dy})
    csv_write(out/'run_plan.csv',plan)
    csv_write(out/'run_metrics.csv',metrics)
    csv_write(out/'comparisons.csv',comparisons)
    manifest={'parameters':dict(zip(('Da','Db','alpha','beta'),parameters)),
      'seed':a.seed,'width':a.width,'original_steps':a.steps,'original_dt':base_dt,
      'source_sha256':hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
      'source_parity_max_abs_error':parity,
      'environment':{'python':platform.python_version(),'numpy':np.__version__},
      'notes':['Original FHN source unmodified. Baseline calls its simulate_pattern.',
       'FHN original boundary conditions are periodic via np.roll.',
       'Spatial test interpolates the seeded initial field periodically; coarse nodes match exactly.',
       'Only one seed/configuration; not a stochastic ensemble.',
       'DPC/DNOS follow declared 512-bin/raw uint8 manuscript protocol, NOT verified as notebook historic pipeline.',
       'Duration comparison is physical evolution, not a numerical convergence error.']}
    (out/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n',encoding='utf-8')
    tex_write(out/'fhn_supplementary_table.tex',parameters,plan,comparisons)
    print('\nCOMPARISONS (field a):')
    for r in comparisons:
        if r['field']=='a': print(f"{r['comparison']}: relL2={r['relative_l2_pct']:.4f}%, RMSE={r['rmse']:.5g}, dDNOS={r['delta_dnos']}, dDPC={r['delta_dpc']}")
    print('Saved to:',out.resolve())

if __name__=='__main__':main()
