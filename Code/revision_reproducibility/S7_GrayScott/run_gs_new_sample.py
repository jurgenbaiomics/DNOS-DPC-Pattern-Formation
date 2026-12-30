#!/usr/bin/env python3
"""Five-run Gray--Scott numerical sensitivity study using user's original update().

Does not invoke original main() because main() performs steps**2 Euler updates
per parameter combination and deletes historical output directories. All five
runs use the uploaded update() kernel without alterations.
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

SOURCE=Path(__file__).with_name('PDE_GSE_TuringPattern_param(1).py')


def load_source():
    spec=importlib.util.spec_from_file_location('original_gray_scott_source',str(SOURCE))
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def seeded_init(src,n,seed):
    np.random.seed(seed)
    return src.gs_initialiser((n,n))


def refined_initial(x):
    """Periodic bilinear interpolation, fine values match every coarse grid node."""
    n=x.shape[0]
    if x.shape!=(n,n): raise ValueError('Expected a square field')
    xp=np.roll(x,-1,axis=0); yp=np.roll(x,-1,axis=1)
    xy=np.roll(xp,-1,axis=1)
    f=np.empty((2*n,2*n),dtype=np.float64)
    f[::2,::2]=x
    f[1::2,::2]=.5*(x+xp)
    f[::2,1::2]=.5*(x+yp)
    f[1::2,1::2]=.25*(x+xp+yp+xy)
    assert np.array_equal(f[::2,::2],x)
    return f


def descriptors(field):
    z=np.asarray(field,dtype=np.float64)
    lo=float(z.min()); hi=float(z.max()); span=hi-lo
    m=dict(min=lo,max=hi,mean=float(z.mean()),span=span,std=float(z.std()))
    if span<1e-10:
        return dict(**m,dn_os=None,dpc=None,note='nearly uniform; avoid amplifying numerical noise')
    v=np.clip((z-lo)/span,0.0,1.0)
    occupied=int(np.count_nonzero(np.histogram(v,bins=512,range=(0.0,1.0))[0]))
    byts=np.rint(v*255.0).astype(np.uint8).tobytes(order='C')
    dpc=len(gzip.compress(byts,compresslevel=9,mtime=0))/len(byts)
    return dict(**m,dn_os=occupied,dpc=dpc,note='')


def compare(ref,target):
    if ref.shape!=target.shape: raise ValueError('Comparison grids must match')
    error=(target-ref).ravel()
    rmse=float(np.sqrt(np.mean(error*error)))
    rel=100*float(np.linalg.norm(error))/max(float(np.linalg.norm(ref.ravel())),1e-12)
    return dict(rmse=rmse,relative_l2_pct=rel)


def csv_save(path,rows):
    with path.open('w',newline='',encoding='utf-8') as fp:
        wr=csv.DictWriter(fp,fieldnames=list(rows[0]))
        wr.writeheader();wr.writerows(rows)


def latex_save(path,pars,plan,comps):
    names={'A-B':'A--B: $\\Delta t=1$ versus $0.5$',
           'B-C':'B--C: $\\Delta t=0.5$ versus $0.25$',
           'C-D':'C--D: $\\Delta x=1$ versus $0.5$',
           'A-E':'A--E: $T$ versus $1.5T$'}
    vals={r['run']:r for r in plan}
    base=vals['A']
    s=['% New standalone Gray--Scott validation sample; NOT the archived Figure 4 sweep.',
       r'\\begin{table}[t]',r'\\centering',
       ('\\caption{Numerical sensitivity of a new Gray--Scott test case '
        f'($D_u={pars[0]:g}$, $D_v={pars[1]:g}$, '
        f'$\\alpha={pars[2]:g}$, $\\beta={pars[3]:g}$; '
        f'$T={base["T"]:g}$, $N={base["n"]}$). '
        'The relative $L^2$ discrepancies refer to concentration fields '
        'at matched physical observation points and times. The spatially '
        'refined solution is sampled at coarse-grid nodes, and DPC is '
        'evaluated at a common image resolution. Duration changes indicate '
        'physical evolution, not a numerical discretisation error.}'),
       r'\\begin{tabular}{llrrr}',r'\\hline',
       r'Comparison & Field & Rel. $L^2$ (\\%) & $\\Delta$DNOS & $\\Delta$DPC \\\\',
       r'\\hline']
    for r in comps:
        fmt=lambda x: '--' if x is None else f'{x:.4g}'
        s.append(f"{names[r['comparison']]} & {r['field']} & {fmt(r['relative_l2_pct'])} & {fmt(r['delta_dnos'])} & {fmt(r['delta_dpc'])} " + r'\\')
    s += [r'\\hline',r'\\end{tabular}',
          r'\\label{tab:gs_new_sample_sensitivity}',r'\\end{table}']
    # Convert doubled LaTeX command escapes to single backslashes, but
    # preserve the two backslashes required to end each tabular row.
    content='\n'.join(s)+'\n'
    lines=[line.replace('\\\\','\\') for line in content.splitlines()]
    for i,line in enumerate(lines):
        if line.startswith(('A--B:', 'B--C:', 'C--D:', 'A--E:')) and line.endswith('\\') and not line.endswith('\\\\'):
            lines[i]=line+'\\'
    path.write_text('\n'.join(lines)+'\n',encoding='utf-8')


def figure_save(out,outputs,pars):
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
    except ImportError:
        return 'matplotlib not installed; plot skipped'
    names=('A','C','D','E')
    fig,axs=plt.subplots(2,4,figsize=(13.6,6.5),constrained_layout=True)
    for i,field in enumerate(('a','b')):
        arrays=[outputs[name][i][::2,::2] if name=='D' else outputs[name][i] for name in names]
        vmin=min(float(z.min()) for z in arrays)
        vmax=max(float(z.max()) for z in arrays)
        for j,(name,z) in enumerate(zip(names,arrays)):
            h=axs[i,j].imshow(z,origin='lower',vmin=vmin,vmax=vmax,cmap='viridis')
            desc={'A':'Baseline','C':'Quarter time step','D':'Half spatial step','E':'1.5x duration'}[name]
            axs[i,j].set_title(f'Field {field}, run {name}: {desc}',fontsize=9)
            axs[i,j].set_xticks([]);axs[i,j].set_yticks([])
            fig.colorbar(h,ax=axs[i,j],shrink=.70)
    fig.suptitle(f'New Gray--Scott numerical sensitivity test: {pars}',fontsize=12)
    fig.savefig(out/'gs_pattern_comparison.png',dpi=175)
    plt.close(fig)
    return None


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--Da',type=float,default=.16)
    p.add_argument('--Db',type=float,default=.08)
    p.add_argument('--alpha',type=float,default=.04)
    p.add_argument('--beta',type=float,default=.06)
    p.add_argument('--width',type=int,default=50)
    p.add_argument('--steps',type=int,default=5000,help='Actual number of Euler updates for baseline A; dt=1.')
    p.add_argument('--seed',type=int,default=20261121)
    p.add_argument('--out',default='NEW_GS_CONVERGENCE_RESULTS')
    a=p.parse_args()
    if a.steps<1 or a.steps%4: p.error('steps must be a positive multiple of 4')
    if a.width<10: p.error('width must be >=10')
    if min(a.Da,a.Db,a.alpha,a.beta)<0: p.error('all parameters must be nonnegative')
    pars=(a.Da,a.Db,a.alpha,a.beta)
    settings=[('A','baseline',a.width,1.0,1.0,a.steps),
              ('B','time_half',a.width,1.0,.5,a.steps*2),
              ('C','time_quarter',a.width,1.0,.25,a.steps*4),
              ('D','space_half',a.width*2,.5,.25,a.steps*4),
              ('E','duration_1p5',a.width,1.0,1.0,a.steps*3//2)]
    for name,kind,n,dx,dt,updates in settings:
        cfl=max(a.Da,a.Db)*dt/(dx*dx)
        if cfl>.25+1e-12: p.error(f'{name} exceeds diffusion CFL: {cfl:g}>0.25')
    src=load_source()
    coarse=seeded_init(src,a.width,a.seed)
    fine=tuple(refined_initial(v) for v in coarse)
    # Check the actual original update against one independently computed Euler step.
    x,y=coarse[0].copy(),coarse[1].copy()
    ox,oy=src.update(x,y,*pars,0,1.,1.,1)
    la=src.laplacian2D(coarse[0],1.)
    lb=src.laplacian2D(coarse[1],1.)
    refa=coarse[0]+(a.Da*la-coarse[0]*coarse[1]*coarse[1]+a.alpha*(1-coarse[0]))
    refb=coarse[1]+(a.Db*lb+coarse[0]*coarse[1]*coarse[1]-(a.alpha+a.beta)*coarse[1])
    parity=max(float(np.max(np.abs(ox-refa))),float(np.max(np.abs(oy-refb))))
    if parity>1e-11: raise RuntimeError('Original source parity test failed: '+str(parity))
    out=Path(a.out)
    out.mkdir(exist_ok=True,parents=True)
    outputs={}; plan=[]; metrics=[]
    for name,kind,n,dx,dt,updates in settings:
        print(f'Run {name}: {n}x{n}, dx={dx}, dt={dt}, Euler updates={updates}, T={dt*updates:g}',flush=True)
        ic=fine if name=='D' else coarse
        v,w=src.update(ic[0].copy(),ic[1].copy(),*pars,0,dt,dx,updates)
        if not (np.isfinite(v).all() and np.isfinite(w).all()):
            raise ArithmeticError(f'Nonfinite state in run {name}')
        outputs[name]=(v.copy(),w.copy())
        np.savez_compressed(out/f'GS_{name}.npz',a=v,b=w)
        plan.append(dict(run=name,purpose=kind,n=n,dx=dx,dt=dt,steps=updates,
                         T=dt*updates,diffusion_ratio=max(a.Da,a.Db)*dt/dx**2))
        for fn,z in zip(('a','b'),(v,w)):
            metrics.append(dict(run=name,field=fn,**descriptors(z)))
    lookup={(r['run'],r['field']):r for r in metrics}
    comps=[]
    for base,target,label in (('A','B','A-B'),('B','C','B-C'),('C','D','C-D'),('A','E','A-E')):
        for index,fn in enumerate(('a','b')):
            ref=outputs[base][index]; dest=outputs[target][index]
            if label=='C-D': dest=dest[::2,::2]
            err=compare(ref,dest)
            one=lookup[(base,fn)];two=descriptors(dest) if label=='C-D' else lookup[(target,fn)]
            dp0=one['dpc']; dp1=two['dpc']
            dn0=one['dn_os'];dn1=two['dn_os']
            comps.append(dict(comparison=label,field=fn,reference=base,test=target,
               **err,delta_dnos=None if dn0 is None or dn1 is None else dn1-dn0,
               delta_dpc=None if dp0 is None or dp1 is None else dp1-dp0,
               dpc_reference=dp0,dpc_test=dp1))
    csv_save(out/'run_plan.csv',plan)
    csv_save(out/'run_metrics.csv',metrics)
    csv_save(out/'comparisons.csv',comps)
    latex_save(out/'gs_supplementary_table.tex',pars,plan,comps)
    fig_note=figure_save(out,outputs,pars)
    manifest={
       'description':'NEW Gray-Scott five-run numerical-sensitivity validation, separate from historical Figure 4',
       'parameters':dict(zip(('Da','Db','alpha','beta'),pars)),
       'source_filename':SOURCE.name,
       'source_sha256':hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
       'seed':a.seed,'base_width':a.width,'base_dx':1.0,'base_dt':1.0,'base_steps_actual_Euler_updates':a.steps,
       'base_T':a.steps*1.0,'source_kernel_one_step_max_abs_error':parity,
       'environment':{'python':platform.python_version(),'numpy':np.__version__},
       'solver':'Original uploaded and unmodified Gray-Scott update() used for all five runs.',
       'boundary_conditions':'Periodic, as implemented by the original laplacian2D().',
       'source_main_loop_note':'Original main() loops over range(steps) and calls update(...,steps) per iteration; consequently steps CLI argument corresponds to steps**2 Euler updates. This validation invokes update() ONCE per run with the stated actual Euler update count.',
       'initial_conditions':'Original gs_initialiser() seeded for 50x50; fine-grid initial data obtained by periodic bilinear interpolation, exact at coarse nodes.',
       'spatial_comparison':'Fine-grid solution sampled at exactly matching coarse nodes; same physical domain length and time step as run C.',
       'descriptor_protocol':'Per-field min-max normalisation; 512-bin occupied histogram (DNOS); gzip(level9) on raw uint8 (DPC). This has not been checked for parity with the historical feature notebook.',
       'duration_note':'Run A versus E is continuing physical evolution, NOT an estimate of discretisation error.',
       'provenance_note':'Parameters selected from the original script example ranges and generate a structured fresh validation case; not claimed as a specific Figure 4 published configuration. The paper Table 2 lists alpha,beta <=0.01 and must be reconciled separately.',
       'limitations':['Single chosen parameter set, single seeded initial condition, no parameter-wide guarantee.','Single spatial refinement is a sensitivity comparison, not a full asymptotic grid-convergence study.'],
       'figure_note':fig_note,
    }
    (out/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n',encoding='utf-8')
    print('\nVerified comparisons:')
    for r in comps:
        print(f"{r['comparison']} field {r['field']}: relL2={r['relative_l2_pct']:.5f}% deltaDNOS={r['delta_dnos']} deltaDPC={r['delta_dpc']}")
    print('Original kernel vs independent Euler step maximum absolute error: ',parity)
    print('Results directory:',out.resolve())

if __name__=='__main__': main()
