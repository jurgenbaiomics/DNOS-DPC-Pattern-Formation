#!/usr/bin/env python3
"""A reproducible five-run FHN numerical-sensitivity experiment.

Run A and E via the original uploaded simulate_pattern() function unchanged.
Runs B, C and D use a numerically parity-checked compiled implementation of
exactly the same periodic five-point forward-Euler stencil, allowing dx/dt
refinements without editing the historical source.
"""
import argparse
import csv
import hashlib
import json
import platform
from pathlib import Path

import numpy as np

from fhn_accel import fhn_euler_numba
from fhn_five_run import (
    initial, refine_initial_periodic, original_module, parity_check,
    descriptor, compare,
)

SOURCE = Path(__file__).with_name('PDE_FHN_TuringPattern_param_V4.py')


def write_csv(filename, rows):
    with filename.open('w', newline='', encoding='utf-8') as handle:
        writer = csv.DictWriter(handle, list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def make_latex(path, pars, rows):
    names = {'A-B': 'A--B: $\\Delta t/2$',
             'B-C': 'B--C: $\\Delta t/4$ vs $\\Delta t/2$',
             'C-D': 'C--D: $\\Delta x/2$',
             'A-E': 'A--E: $1.5T$'}
    fmt = lambda v: '--' if v is None else f'{v:.4g}'
    head = (
        '% Auxiliary FHN test, NOT claimed as historic Figure 5 provenance.\n'
        '\\begin{table}[t]\n\\centering\n'
        '\\caption{Numerical sensitivity for a new FitzHugh--Nagumo test at '
        f'$D_a={pars[0]:g}$, $D_b={pars[1]:g}$, '
        f'$\\alpha={pars[2]:g}$, $\\beta={pars[3]:g}$, '
        '$T=20$. Reported differences are relative $L^2$ discrepancies '
        'between paired final concentration fields, not errors against '
        'an exact solution. The spatially refined solution is sampled '
        'at the same observation points as the coarse grid. '
        'Duration changes represent physical evolution rather than '
        'a discretisation error.}\n'
        '\\begin{tabular}{llrrr}\n\\hline\n'
        'Comparison & Field & Relative $L^2$ (\\%) & $\\Delta$DNOS & $\\Delta$DPC \\\\\n'
        '\\hline\n'
    )
    body = ''
    for row in rows:
        body += (
            f"{names[row['comparison']]} & {row['field']} & "
            f"{fmt(row['relative_l2_pct'])} & {fmt(row['delta_dnos'])} & "
            f"{fmt(row['delta_dpc'])} \\\\\n"
        )
    path.write_text(head + body + '\\hline\n\\end{tabular}\n'
                    '\\label{tab:fhn_new_sample_sensitivity}\n\\end{table}\n', encoding='utf-8')


def create_figure(out, outputs):
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
    except ImportError:
        return 'matplotlib is unavailable; figure not generated'
    names = ('A', 'C', 'D', 'E')
    fig, axes = plt.subplots(2, 4, figsize=(13.4, 7.0), constrained_layout=True)
    for idx, field in enumerate(('a', 'b')):
        data = [outputs[name][idx][::2, ::2] if name == 'D' else outputs[name][idx]
                for name in names]
        lo = min(float(np.min(z)) for z in data)
        hi = max(float(np.max(z)) for z in data)
        for j, (name, z) in enumerate(zip(names, data)):
            img = axes[idx,j].imshow(z, origin='lower', vmin=lo, vmax=hi)
            axes[idx,j].set_title(f'{field}: {name}' + (' (fine grid sampled)' if name == 'D' else ''))
            axes[idx,j].set_xticks([]); axes[idx,j].set_yticks([])
            fig.colorbar(img, ax=axes[idx,j], shrink=.65)
    fig.suptitle('New FHN numerical sensitivity test | matched 50x50 display grids')
    fig.savefig(out/'fhn_pattern_comparison.png', dpi=180)
    plt.close(fig)
    return None


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--Da',type=float,default=1.0)
    parser.add_argument('--Db',type=float,default=30.0)
    parser.add_argument('--alpha',type=float,default=.05)
    parser.add_argument('--beta',type=float,default=2.0)
    parser.add_argument('--width',type=int,default=50)
    parser.add_argument('--steps',type=int,default=20000)
    parser.add_argument('--seed',type=int,default=20261121)
    parser.add_argument('--out',default='NEW_FHN_CONVERGENCE_RESULTS')
    args=parser.parse_args()
    if args.steps<=0 or args.steps%2:
        parser.error('steps must be a positive even integer')
    if args.width<10 or args.Da<0 or args.Db<0:
        parser.error('width >=10 and diffusion coefficients >=0 are required')
    pars=(args.Da,args.Db,args.alpha,args.beta)
    src=original_module()
    parity=parity_check(src,args.seed,pars)
    t_base=args.steps*.001
    n=args.width
    settings=[('A','baseline',n,1.,.001,args.steps),
              ('B','dt_half',n,1.,.0005,args.steps*2),
              ('C','dt_quarter',n,1.,.00025,args.steps*4),
              ('D','dx_half',2*n,.5,.00025,args.steps*4),
              ('E','duration_1_5x',n,1.,.001,args.steps*3//2)]
    for name,kind,m,dx,dt,steps in settings:
        ratio=max(pars[0],pars[1])*dt/(dx*dx)
        if ratio>.25+1e-12:
            parser.error(f'{name}: diffusion CFL ratio {ratio:.6g} > 0.25')
    out=Path(args.out)
    out.mkdir(parents=True,exist_ok=True)
    coarse=initial(n,args.seed)
    fine=tuple(refine_initial_periodic(x) for x in coarse)
    outputs={}; plan=[];metrics=[]
    for name,kind,m,dx,dt,steps in settings:
        print(f'{name}  {m}x{m}, dx={dx}, dt={dt}, updates={steps}, T={dt*steps}',flush=True)
        if name in ('A','E'):
            np.random.seed(args.seed)
            x,y=src.simulate_pattern(*pars,width=n,steps=steps,model='FHN')
        else:
            x,y=fhn_euler_numba(*(fine if name=='D' else coarse),
                *pars,dt,dx,steps)
        if not np.isfinite(x).all() or not np.isfinite(y).all():
            raise ArithmeticError(f'Nonfinite results in {name}')
        outputs[name]=(x,y)
        np.savez_compressed(out/f'FHN_{name}.npz', a=x,b=y)
        plan.append(dict(run=name,purpose=kind,n=m,dx=dx,dt=dt,steps=steps,T=steps*dt,
                         diffusion_ratio=max(pars[:2])*dt/dx**2))
        for field,z in [('a',x),('b',y)]:
            metrics.append(dict(run=name,field=field,**descriptor(z)))
    # Long-run parity against source for the exact baseline settings.
    va,vb=fhn_euler_numba(*coarse,*pars,.001,1.,args.steps)
    long_parity=max(float(np.max(np.abs(outputs['A'][0]-va))),
                    float(np.max(np.abs(outputs['A'][1]-vb))))
    if long_parity>1e-10:
        raise RuntimeError('Numba stencil diverges from original baseline: '+str(long_parity))
    lookup={(row['run'],row['field']):row for row in metrics}
    comps=[]
    for reference,target,label in (('A','B','A-B'),('B','C','B-C'),('C','D','C-D'),('A','E','A-E')):
        for i,field in enumerate(('a','b')):
            left=outputs[reference][i]
            right=outputs[target][i]
            if label=='C-D':right=right[::2,::2]
            diff=compare(left,right)
            desc_left=lookup[(reference,field)]
            desc_right=descriptor(right) if label=='C-D' else lookup[(target,field)]
            dn0=desc_left['dn_os']; dn1=desc_right['dn_os']
            dpc0=desc_left['dpc'];dpc1=desc_right['dpc']
            comps.append(dict(comparison=label,field=field,reference=reference,test=target,**diff,
                 delta_dnos=None if dn0 is None or dn1 is None else dn1-dn0,
                 delta_dpc=None if dpc0 is None or dpc1 is None else dpc1-dpc0,
                 dpc_reference=dpc0,dpc_test=dpc1))
    write_csv(out/'run_plan.csv',plan)
    write_csv(out/'run_metrics.csv',metrics)
    write_csv(out/'comparisons.csv',comps)
    make_latex(out/'fhn_supplementary_table.tex',pars,comps)
    fig_error=create_figure(out,outputs)
    notes={
      'parameters':dict(zip(('Da','Db','alpha','beta'),pars)),
      'seed':args.seed,'base_n':n,'base_dt':.001,'base_dx':1.,'base_T':t_base,
      'original_file':SOURCE.name,'original_sha256':hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
      'source_parity_max_abs_three_steps':parity,
      'numba_vs_original_full_baseline_max_abs':long_parity,
      'python':platform.python_version(), 'numpy':np.__version__,
      'initial_conditions':'Original Gaussian random fields, fixed seed; fine grid periodically interpolated from matching coarse fields.',
      'solver':'Original unchanged simulate_pattern used for A and E. B,C,D use equivalent parity-checked Numba Euler stencil with adjustable dt and dx.',
      'provenance':'New controlled numerical-validation sample; not a member of the historic FHN alpha=-10...18.5 parameter grid, and does not directly validate published Figure 5.',
      'measurement':'DNOS uses 512-bin occupied histogram on per-field min-max normalised intensity. DPC uses raw uint8 gzip9. These descriptors have not been matched to historical notebook cache.',
      'duration_note':'A vs E is continuing physical evolution at two final times, not an error against an exact solution.',
      'figure_note':fig_error,
    }
    (out/'manifest.json').write_text(json.dumps(notes,indent=2)+'\n',encoding='utf-8')
    print('\nVERIFIED COMPARISONS (both fields):',flush=True)
    for row in comps:
        print(f" {row['comparison']:3} {row['field']} relL2={row['relative_l2_pct']:9.5f}% "
              f"deltaDNOS={str(row['delta_dnos']):>4} deltaDPC={str(row['delta_dpc']):>8}")
    print(f'Source-vs-compiled long-run parity: {long_parity:.3g}')
    print('Results:',out.resolve())

if __name__=='__main__':main()
